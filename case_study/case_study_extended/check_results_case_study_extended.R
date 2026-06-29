rm(list=ls())

library(dplyr)
library(tidyr)
library(ggplot2)

# ----------------------------------------------------- ONLY GMWMX  ALL STATIONS
# # # load all stations with gmwmx
# load("R/case_study_extended/results/mat_result_simulation_2024-12-28_20-53-40.rda")
# length(unique(df_all_results$station_name))
# sum(df_all_results$time_gmwmx) / 60 / 60 
# 
# # je comprend pas pourquoi jai des stations avec moins de 15 ans de data... bordel
# fifteen_years_daily_data = round(15 * 364.24)
# df_all_results = df_all_results %>% filter(n_without_missing_value >= fifteen_years_daily_data)
# 
# # remove stations where effective data points is less than a year
# df_all_results = df_all_results %>% filter(n_with_missing_value > 364.25)
# 
# dim(df_all_results)[1]/3
# length(unique(df_all_results$station_name))
# dim(df_all_results)
# # statistics on all time series analyzed by gmwmx
# range(df_all_results$n_with_missing_value)
# df_all_results$prop_missing = (df_all_results$n_without_missing_value - df_all_results$n_with_missing_value) / df_all_results$n_without_missing_value
# 
# range(df_all_results$prop_missing)
# median(df_all_results$prop_missing)
# quantile(df_all_results$prop_missing)


# --------------------------------------------------- GMWMX AND MLE


# array_specified =6529
# id_not_done  = which(! 1:array_specified %in% unique(df_all_results$id_slurm))
# length(id_not_done) / array_specified
# 

# load all stations with mle also 
load("R/case_study_extended/results/mat_result_simulation_2025-01-06_17-45-59.rda")
length(unique(df_all_results$station_name))
dim(df_all_results)





# remove standard deviation too big because there are numerical problems there
boxplot(df_all_results$beta_hat_trend, df_all_results$beta_hat_trend_mle)
boxplot(df_all_results$std_beta_hat_trend , df_all_results$std_beta_hat_trend_mle)


id_to_remove = which(df_all_results$std_beta_hat_trend > 1e-3)
id_to_remove
station_to_remove = unique(df_all_results[id_to_remove, "station_name"])

# proportion results removed
length(station_to_remove)/length(unique(df_all_results$station_name))

# filter out these station
df_all_results = df_all_results %>% filter(!station_name %in% station_to_remove)
dim(df_all_results)[1] / 3

# find id of station where we select wn matern rw and they select wn fl rw
id_to_remove = which(df_all_results$selected_model == "wn_matern_rw" & df_all_results$selected_model_aic == "wn_fl_rw")
station_to_remove = unique(df_all_results[id_to_remove, "station_name"])
df_all_results = df_all_results %>% filter(!station_name %in% station_to_remove)


# same for wn matern rw and they select wn pl
id_to_remove = which(df_all_results$selected_model == "wn_matern_rw" & df_all_results$selected_model_aic == "wn_fl")
length(id_to_remove)
station_to_remove = unique(df_all_results[id_to_remove, "station_name"])
df_all_results = df_all_results %>% filter(!station_name %in% station_to_remove)

dim(df_all_results)[1] / 3
boxplot(df_all_results$std_beta_hat_trend, df_all_results$std_beta_hat_trend_mle)


# select randomly 300 stations
set.seed(12345)
all_stations = unique(df_all_results$station_name)
id_stations_selected = sample(x = 1:length(all_stations), size = 300)
selected_stations = all_stations[id_stations_selected]
df_all_results = df_all_results %>% filter(station_name %in% selected_stations)

# check time
sum(df_all_results$time_mle) / 60 / 60 / 24
sum(df_all_results$time_gmwmx) / 60 / 60 
sum(df_all_results$time_mle) / sum(df_all_results$time_gmwmx)

boxplot(df_all_results$beta_hat_trend, df_all_results$beta_hat_trend_mle)
boxplot(df_all_results$std_beta_hat_trend, df_all_results$std_beta_hat_trend_mle, outline = T)





# ------------ statistics on these stations

df_all_results$prop_missing = (df_all_results$n_without_missing_value - df_all_results$n_with_missing_value) / df_all_results$n_without_missing_value

range(df_all_results$prop_missing)
median(df_all_results$prop_missing)
quantile(df_all_results$prop_missing)
range(df_all_results$n_with_missing_value)





# -----------------------------------
# -----------PLOT

library(tikzDevice)
tikz(file  = "R/case_study_extended/plot/plot_network_station_north_america.tex", width = 9, height = 6, standAlone = T)










# plot these stations

par(xpd = F) 
# plot all long stations
val_left_side = 4.5
par(mar=c(2.5,val_left_side,1,9))



# sett plot limits
xlims = c(-180, 180)
ylims = c(-90,90)

# sett plot limits
xlims = c(-129, -55)
ylims = c(9,51)

# plot
plot(NA, xlim = xlims, ylim = ylims, las = 1,
     ylab = "",xlab="",
     xaxt="n", yaxt="n"
)

# Define longitude labels (X° E/W)
delta_long = 20
lon_labels <- sapply(seq(-180, 180, by=delta_long), function(x) {
  if (x < 0) paste0(abs(x), "° W")
  else if (x > 0) paste0(x, "° E")
  else "0°"
})

delta_lat = 10
# Define latitude labels (X° N/S)
lat_labels <- sapply(seq(-90, 90, by=delta_lat), function(y) {
  if (y < 0) paste0(abs(y), "° S")
  else if (y > 0) paste0(y, "° N")
  else "0°"
})

# Plot the axes
cex_lab=1.5
axis(side = 1, at = seq(-180, 180, by=delta_long), labels = lon_labels, cex.axis= cex_lab)
axis(side = 2, at = seq(-90, 90, by=delta_lat), labels = lat_labels, las=1, cex.axis= cex_lab)


# load relief
library(raster)
# relief <- raster("R/case_study//relief3/exportImage.tiff")
relief <- raster("R/case_study_extended/relief/exportImage.tiff")
# relief=raster("R/case_study_extended/relief/ETOPO_2022_v1_30s_N90W180_bed.tif")
# relief <- raster("R/case_study//relief/ETOPO1_Bed_g_geotiff.tif")


# relief1 <- raster("R/case_study_extended/relief/ETOPO_2022_v1_15s_N60W060_bed.tif")
# relief2 <- raster("R/case_study_extended/relief/ETOPO_2022_v1_15s_N60W060_bed.tif")
# relief3 <- raster("R/case_study_extended/relief/ETOPO_2022_v1_15s_N75W015_bed.tif")
# relief4 <- raster("R/case_study_extended/relief/ETOPO_2022_v1_15s_N75W030_bed.tif")
# relief5 <- raster("R/case_study_extended/relief/ETOPO_2022_v1_15s_N75W045_bed.tif")
# 
# relief_merged = merge (relief, relief1)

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
# raster::plot(relief_merged, col = cols, breaks = breaks, las = 1, add = T, legend = F)

# add grid
for(i in seq(-180, 180, by=delta_long)){
  abline(v = i, col="grey60", lty=2)
}

for(i in seq(-90, 90, by=delta_lat)){
  abline(h = i, col="grey60", lty=2)
}


tmp=tempdir()
world <- geodata::world(path = tmp)
library(sf)
countries_sf <- st_as_sf(world)
plot(countries_sf$geometry, add = TRUE, border = "black", lwd = 1)

df_position = gmwmx2::download_all_stations_ngl()
colnames(df_position)
df = dplyr::left_join(df_all_results, df_position, by="station_name")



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


points(df$longitude, df$latitude, pch=16, cex=.7, col=make_transparent("black"))

# SCALE arrows and transform to minimeters

df$beta_hat_trend_scaled_gmwmx_mm = df$beta_hat_trend* 364.25 * 1000
df$beta_hat_trend_scaled_mle_mm = df$beta_hat_trend_mle* 364.25* 1000

df$std_beta_hat_trend_scaled_gmwmx_mm = df$std_beta_hat_trend* 364.25 * 1000
df$std_beta_hat_trend_scaled_mle_mm = df$std_beta_hat_trend_mle * 364.25 * 1000

# pivot
colnames(df)
df_2 = df %>% dplyr::select(station_name, component,latitude, longitude,
              beta_hat_trend_scaled_gmwmx_mm,
              beta_hat_trend_scaled_mle_mm,
              std_beta_hat_trend_scaled_gmwmx_mm,
              std_beta_hat_trend_scaled_mle_mm) %>%
  pivot_wider(
    names_from = component,
    values_from = c(beta_hat_trend_scaled_gmwmx_mm, beta_hat_trend_scaled_mle_mm,
                    std_beta_hat_trend_scaled_gmwmx_mm, std_beta_hat_trend_scaled_mle_mm),
    names_sep = "_"  
  ) 


# compute uncertainty
colnames(df_2)
df_2$uncertainty_NE_gmwmx <- sqrt((df_2$std_beta_hat_trend_scaled_gmwmx_mm_N)^2 + (df_2$std_beta_hat_trend_scaled_gmwmx_mm_E)^2)
df_2$uncertainty_NE_mle <- sqrt((df_2$std_beta_hat_trend_scaled_mle_mm_N)^2 + (df_2$std_beta_hat_trend_scaled_mle_mm_E)^2)

# define breaks
breaks_col <- unique(quantile(c(df_2$uncertainty_NE_gmwmx)))
range(df_2$uncertainty_NE_gmwmx)
range(df_2$uncertainty_NE_mle)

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

# create column color on df
df_2$color_std_NE_gmwmx <- make_transparent(sapply(df_2$uncertainty_NE_gmwmx, get_color, breaks = breaks_col, palette = palette_breaks),
                                      alpha = .5
)

# remove too big
df_2 =df_2[-213, ]

scale_arrow=.2
shape::Arrows(
  x0 = df_2$longitude, 
  y0 = df_2$latitude,
  x1 = df_2$longitude + df_2$beta_hat_trend_scaled_gmwmx_mm_E * scale_arrow,
  y1 = df_2$latitude + df_2$beta_hat_trend_scaled_gmwmx_mm_N * scale_arrow,
  col =df_2$color_std_NE_gmwmx,
  arr.type = "triangle",
  arr.length = .10,
  arr.width = .1
)

# boxplot(df_2$beta_hat_trend_scaled_gmwmx_mm_N )

# Convert breaks to scientific notation
breaks_col_sci <-breaks_col

# Draw a vertical color bar
par(xpd=T)
color_bar_height <- seq(ylims[1], ylims[2], length.out = length(palette_breaks) + 1)
rect(xleft = xlims[2] + 10, ybottom = head(color_bar_height, -1),
     xright = xlims[2] + 12, ytop = tail(color_bar_height, -1),
     col = palette_breaks, border = T)

# Add the legend labels on the right of the color bar
cex_axis_legend=1.2
axis(side = 4, at = color_bar_height, labels = round(breaks_col_sci,2 ), las = 1, 
     line = 3.8, tick = FALSE, cex.axis =cex_axis_legend)

# text(text = "Uncertainty NE",x= xlims[2] + 6, y = tail(color_bar_height, -1))
# mtext(side = 3, text = "test", )
cex_legend = 1.4
mtext("Uncertainty NE mm/year", side = 4, line = .5, cex =cex_legend )




box()

ten_mm_per_year = 20
ten_mm_per_year_scaled = ten_mm_per_year*scale_arrow
x_start = xlims[1]+5
y = ylims[1]+0.5


shape::Arrows(
  x0 = x_start, 
  y0 = y,
  x1 = x_start+ten_mm_per_year_scaled,
  y1 = y,
  col ="black",
  arr.type = "triangle",
  arr.length = .10,
  arr.width = .1
)

# segments(x0 = x_start, y0 = y, x1 = x_start+ten_mm_per_year_scaled, y1 = y)
# delta_y= .25
# segments(x0 = x_start, x1 = x_start, y0 = y+delta_y, y1 = y-delta_y)
# segments(x0 =  x_start+ten_mm_per_year_scaled, x1 =  x_start+ten_mm_per_year_scaled, y0 = y+delta_y, y1 = y-delta_y)
txt_size = 1.2
text(x = x_start+ten_mm_per_year_scaled/2,
     y = y+.4,
     pos = 3,cex=txt_size,
     labels = "20 mm/year")

dev.off()



#  compile in pdf
system("pdflatex -output-directory='R/case_study_extended/plot' R/case_study_extended/plot/plot_network_station_north_america.tex")












# ------------------------------- check conclusion obtained from both estimation procedure 
# on significance of beta hat and on length of confidence intervals


df_all_results$p_value_gmwmx = 2 * pnorm(abs(df_all_results$beta_hat_trend / df_all_results$std_beta_hat_trend), lower.tail = FALSE)
df_all_results$p_value_mle = 2 * pnorm(abs(df_all_results$beta_hat_trend_mle / df_all_results$std_beta_hat_trend_mle), lower.tail = FALSE)

# compute if significant
df_all_results$significance_gmwmx = ifelse(df_all_results$p_value_gmwmx<.05, 1, 0)
df_all_results$significance_mle = ifelse(df_all_results$p_value_mle<.05, 1, 0)

# check if same results
df_all_results$same_conclusion_gmwmx_mle = ifelse(df_all_results$significance_gmwmx == df_all_results$significance_mle, 1, 0)
mean(df_all_results$same_conclusion_gmwmx_mle)


# Create a mapping from current names to desired display names
name_mapping <- c(
  "wn_pl" = "WN + PL",
  "wn_fl" = "WN + FL",
  "wn_matern" = "WN + MAT",
  "wn_pl_rw" = "WN + PL + RW",
  "wn_fl_rw" = "WN + FL + RW",
  "wn_matern_rw" = "WN + MAT + RW"
)

model_order <- c("wn_pl", "wn_fl", "wn_matern", 
                 "wn_pl_rw", "wn_fl_rw", "wn_matern_rw")


# Aggregate data: Compute mean and count for each model combination
df_summary <- df_all_results %>%
  group_by(selected_model, selected_model_aic) %>%
  summarise(
    avg_same_conclusion = mean(same_conclusion_gmwmx_mle, na.rm = TRUE),
    n_cases = n()
  ) %>%
  ungroup()%>%
  mutate(
    selected_model = factor(selected_model, levels = model_order),
    selected_model_aic = factor(selected_model_aic, levels = model_order),
    label_text = sprintf("%.2f\n(%d)", avg_same_conclusion, n_cases)
  )


# Update the df_summary dataframe with the new labels using the mapping
df_summary <- df_summary %>%
  mutate(
    selected_model = recode(selected_model, !!!name_mapping),
    selected_model_aic = recode(selected_model_aic, !!!name_mapping)
  )


ggplot(df_summary, aes(x = selected_model, y = selected_model_aic)) +
  geom_tile(fill = "white", color = "black") +  # Keep grid structure
  geom_text(aes(label = label_text), color = "black", size = 4) +  # Add text labels
  labs(
    title = "Proportion Agreement and Case Count by Model Combination",
    x = "Selected Model GMWMX",
    y = "Selected Model AIC"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# install.packages("paletteer")
# library(paletteer)
# Define the color vector with the provided hex codes
benedictus_colors <- c("#9A133DFF", "#B93961FF", "#D8527CFF", "#F28AAAFF", "#A1C2EDFF",
                       "#6996E3FF", "#4060C8FF", "#1A318BFF")



# 
library(tikzDevice)
tikz(file  = "R/case_study_extended/plot/plot_agreement.tex",      width = 10, height = 8, standAlone = T)


# 
# 
# ggplot(df_summary, aes(x = selected_model, y = selected_model_aic)) +
#   geom_point(aes(size = n_cases, color = avg_same_conclusion), alpha = 0.8) +  # Circles with size & color
#   scale_size(range = c(2, 25)) +  # Adjust circle size range to make differences more pronounced
#   # geom_text(aes(label = sprintf("%d%%", round(avg_same_conclusion * 100, 0))),  # Proportion agreement label as percentage
#   #           color = "black", size = 4, hjust = 0.5, vjust = 0)  +  # Position above the circle
#   # geom_text(aes(label = sprintf("%d", n_cases)),  # Number of cases label
#   #           color = "black", size = 4, hjust = 0.5, vjust = 1.5) +  
# 
#   scale_color_gradientn(colors =benedictus_colors,
#   limits = c(.4, 1)) +  # Ensure the gradient covers the full range
#   labs(
#     # title = "Agreement proportion and case count by model combination",
#     x = "Selected model GMWMX",
#     y = "Selected model AIC",
#     size = "Number of cases",
#     color = "Proportion agreement"
#   ) +
#   theme_minimal() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1, size=12),
#         axis.text.y = element_text( hjust = 1, size = 12))








df_summary <- df_summary %>%
  mutate(label_text = sprintf("%d\\%%", round(avg_same_conclusion * 100, 0)),
         hjust_adj = 0.1 * nchar(label_text))
df_summary


# Plot with dynamically adjusted hjust for text labels
ggplot(df_summary, aes(x = selected_model, y = selected_model_aic)) +
  geom_point(aes(size = n_cases, color = avg_same_conclusion), alpha = 0.8) +  # Circles with size & color
  scale_size(range = c(6, 30)) +  # Adjust circle size range to make differences more pronounced
  # geom_text(aes(label = label_text),  # Proportion agreement label as percentage
  #           color = "white", size = 2, vjust = .5,  hjust = df_summary$hjust_adj+.1) +  # Dynamically adjust hjust
  scale_color_gradientn(colors = benedictus_colors, limits = c(0, 1)) +  # Ensure the gradient covers the full range
  labs(
    # title = "Agreement Proportion and Case Count by Model Combination",
    x = "Selected model WAMORE criterion",
    y = "Selected model AIC",
    size = "Number of cases",
    color = "Proportion agreement"
  ) +
  theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size=14, color="black"),
          axis.text.y = element_text( hjust = 1, size = 14, color="black"),
          axis.title.x = element_text(size = 20),
          axis.title.y = element_text(size = 20),
          legend.text  = element_text(size = 16),   # labels inside the legend
          legend.title = element_text(size = 20, margin = margin(b = 20))
          )


dev.off()

#  compile in pdf
system("pdflatex -output-directory='R/case_study_extended/plot/' R/case_study_extended/plot/plot_agreement.tex")




# -------------------------------------- create confidence intervals and check median length



# create upper and lower confidence intervals on trend

alpha=0.05
quantile_normal = qnorm(1-alpha/2)
df_all_results$upper_ci_gmwmx = df_all_results$beta_hat_trend  + quantile_normal *   df_all_results$std_beta_hat_trend
df_all_results$lower_ci_gmwmx = df_all_results$beta_hat_trend  - quantile_normal *   df_all_results$std_beta_hat_trend
df_all_results$length_ci_gmwmx = df_all_results$upper_ci_gmwmx -df_all_results$lower_ci_gmwmx


df_all_results$upper_ci_mle = df_all_results$beta_hat_trend_mle  + quantile_normal *   df_all_results$std_beta_hat_trend_mle
df_all_results$lower_ci_mle = df_all_results$beta_hat_trend_mle  - quantile_normal *   df_all_results$std_beta_hat_trend_mle
df_all_results$length_ci_mle = df_all_results$upper_ci_mle -df_all_results$lower_ci_mle


median(df_all_results$length_ci_gmwmx)
IQR(df_all_results$length_ci_gmwmx)
median(df_all_results$length_ci_mle)
IQR(df_all_results$length_ci_mle)


df_all_results$ratio_length_ci_gmwmx_over_mle = df_all_results$length_ci_gmwmx / df_all_results$length_ci_mle

df_all_results$selected_model_gmwmx_aic = paste0(df_all_results$selected_model, "_",df_all_results$selected_model_aic)

# ggplot(df_all_results, aes(x = selected_model_gmwmx_aic, y = ratio_length_ci_gmwmx_over_mle)) +
#   geom_boxplot() +
#   labs(title = "Boxplot of Numerical Variable by Categorical Variable",
#        x = "Categorical Variable",
#        y = "Numerical Variable") +
#   theme_minimal()
# 
# 
# 
# Aggregate data: Compute mean and count for each model combination
df_summary_length_ci <- df_all_results %>%
  group_by(selected_model, selected_model_aic) %>%
  summarise(
    median_ratio_length_ci_gmwmx_over_mle = median(ratio_length_ci_gmwmx_over_mle, na.rm = TRUE),
    n_cases = n()
  ) %>%
  ungroup()%>%
  mutate(
    selected_model = factor(selected_model, levels = model_order),
    selected_model_aic = factor(selected_model_aic, levels = model_order)
  )



# Update the df_summary dataframe with the new labels using the mapping
df_summary_length_ci <- df_summary_length_ci %>%
  mutate(
    selected_model = recode(selected_model, !!!name_mapping),
    selected_model_aic = recode(selected_model_aic, !!!name_mapping)
  )

# id_same_model = which(df_summary_length_ci$selected_model == df_summary_length_ci$selected_model_aic)
# df_summary_length_ci_sub = df_summary_length_ci[id_same_model, ]


df_summary_length_ci$median_ratio_length_ci_gmwmx_over_mle









# ----------------------- graph

tikz(file  = "R/case_study_extended/plot/median_ratio_length_ci.tex",
     width = 9, height = 7, standAlone = T)


ggplot(df_summary_length_ci, aes(x = selected_model, y = selected_model_aic)) +
  geom_tile(fill = "white", color = "black") +  # Keep grid structure
  geom_text(aes(label = round(median_ratio_length_ci_gmwmx_over_mle,2)), color = "black", size = 4) + 
  geom_text(aes(label = paste0("$n=$ ", n_cases)), color = "black", size = 4, vjust=2) +
  
  
  # Add text labels
  labs(
    title = "Median ratio length CI WAMORE over MLE",
    x = "Selected Model WAMORE criterion",
    y = "Selected Model AIC"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size=12, color="black"),
        axis.text.y = element_text( hjust = 1, size = 12, color="black"))+

  theme(axis.text.x = element_text(angle = 45, hjust = 1, size=14, color="black"),
        axis.text.y = element_text( hjust = 1, size = 14, color="black"),
        axis.title.x = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        plot.title = element_text(size = 21)
  )


dev.off()

#  compile in pdf
system("pdflatex -output-directory='R/case_study_extended/plot/' R/case_study_extended/plot/median_ratio_length_ci.tex")













# ----------------------------------------------- previous analysis

category_counts <- as.data.frame(table(df_all_results$selected_model_aic))

colnames(category_counts) <- c("Category", "Count")



# check model wn matern

library(ggplot2)
# Barplot using ggplot2
ggplot(category_counts, aes(x = Category, y = Count, fill = Category)) +
  geom_bar(stat = "identity") +
  labs(title = "Barplot of Categories", x = "Category", y = "Count") +
  theme_minimal()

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

# plot subset per proportion of missing
colnames(df_velocities_gmwmx_and_mle)
df_velocities_gmwmx_and_mle$prop_missing = (df_velocities_gmwmx_and_mle$n_without_missing_value - df_velocities_gmwmx_and_mle$n_with_missing_value) / df_velocities_gmwmx_and_mle$n_without_missing_value
boxplot(df_velocities_gmwmx_and_mle$prop_missing)
boxplot(df_velocities_gmwmx_and_mle$n_without_missing_value)

# identify stationary model in gmwmx procedure
df_velocities_gmwmx_and_mle$stationary_model_for_low_bias = ifelse(df_velocities_gmwmx_and_mle$low_bias_model %in% c("wn_pl", "wn_matern"), 1, 0 )

# plot time
library(ggplot2)

# per model
ggplot(df_velocities_gmwmx_and_mle, aes(x = n_without_missing_value, y = time_mle, color=selected_model_aic)) +
  geom_point(size = 3) +
  theme_minimal()

ggplot(df_velocities_gmwmx_and_mle, aes(x = n_without_missing_value, y = time_gmwmx, color=selected_model)) +
  geom_point(size = 3) +
  theme_minimal()

ggplot(df_velocities_gmwmx_and_mle, aes(x = n_without_missing_value, y = time_mle)) +
  geom_point(aes(color = prop_missing, shape = selected_model_aic), size = 3) +
  theme_minimal() +
  labs(
    color = "Proportion Missing", # Adjust legend title for color
    shape = "Selected Model",     # Adjust legend title for shape
    x = "Number Without Missing Values",
    y = "Time (MLE)"
  )

ggplot(df_velocities_gmwmx_and_mle, aes(x = n_without_missing_value, y = time_gmwmx)) +
  geom_point(aes(color = prop_missing, shape = low_bias_model), size = 3) +
  theme_minimal() +
  labs(
    color = "Proportion Missing", # Adjust legend title for color
    shape = "Low Bias model",     # Adjust legend title for shape
    x = "Number Without Missing Values",
    y = "Time (MLE)"
  )


ggplot(df_velocities_gmwmx_and_mle, aes(x = n_without_missing_value, y = time_gmwmx, color=stationary_model_for_low_bias)) +
  geom_point(size = 3) +
  theme_minimal()

# time per proportion of missing
ggplot(df_velocities_gmwmx_and_mle, aes(x = n_without_missing_value, y = time_gmwmx, color=prop_missing)) +
  geom_point(size = 3) +
  # scale_color_viridis_c() +  # For continuous color gradient
  theme_minimal()

ggplot(df_velocities_gmwmx_and_mle, aes(x = n_without_missing_value, y = time_mle, color=prop_missing)) +
  geom_point(size = 3) +
  # scale_color_viridis_c() +  # For continuous color gradient
  theme_minimal()

# difference in estimated parameters
df_velocities_gmwmx_and_mle$relative_diff_estimated_beta = abs( (df_velocities_gmwmx_and_mle$trend_gmwmx_scaled - df_velocities_gmwmx_and_mle$trend_mle_scaled) / df_velocities_gmwmx_and_mle$trend_gmwmx_scaled)
boxplot(df_velocities_gmwmx_and_mle$relative_diff_estimated_beta, outline = F)
df_velocities_gmwmx_and_mle$relative_diff_estimated_std_beta = abs( (df_velocities_gmwmx_and_mle$std_trend_gmwmx_scaled - df_velocities_gmwmx_and_mle$std_trend_mle_scaled) / df_velocities_gmwmx_and_mle$std_trend_gmwmx_scaled)
boxplot(df_velocities_gmwmx_and_mle$relative_diff_estimated_std_beta, outline = F)

# identify if same model
df_velocities_gmwmx_and_mle$same_model_selected = ifelse(df_velocities_gmwmx_and_mle$selected_model == df_velocities_gmwmx_and_mle$selected_model_aic , 1, 0)

df_velocities_gmwmx_and_mle$hector_no_approx_stoch_mdl = ifelse(df_velocities_gmwmx_and_mle$selected_model_aic %in% c("wn_pl", "wn_matern"), 1, 0)
boxplot(df_velocities_gmwmx_and_mle$relative_diff_estimated_std_beta ~ df_velocities_gmwmx_and_mle$hector_no_approx_stoch_mdl, outline=F)

# based on the selected model
boxplot(df_velocities_gmwmx_and_mle$relative_diff_estimated_std_beta ~ df_velocities_gmwmx_and_mle$same_model_selected , outline=F)


# Compute the average difference for each combination
df_summary <- df_velocities_gmwmx_and_mle %>%
  group_by(selected_model, selected_model_aic) %>%
  summarise(avg_relative_diff_estimated_std_beta = mean(relative_diff_estimated_std_beta, na.rm = TRUE),
            avg_relative_diff_estimated_beta = mean(relative_diff_estimated_beta, na.rm = TRUE),
            n_cases = n(), # Count the number of cases,
            .groups = "drop")


# check on df summary the same selected stochastic model
df_summary_2 = df_summary %>% filter(selected_model_aic == selected_model)


# Create a heatmap with respect to model
ggplot(df_summary, aes(x = selected_model, y = selected_model_aic, fill = avg_relative_diff_estimated_std_beta)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  
  geom_text(aes(label = n_cases), color = "black", size = 4) +
  labs(
    title = "Average Difference by Model Combination",
    x = "Selected Model GMWMX",
    y = "Selected Model AIC",
    fill = "Avg Difference"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Create a heatmap
ggplot(df_summary, aes(x = selected_model, y = selected_model_aic, fill = avg_relative_diff_estimated_beta)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  
  geom_text(aes(label = n_cases), color = "black", size = 4) +
  labs(
    title = "Average Difference by Model Combination",
    x = "Selected Model GMWMX",
    y = "Selected Model AIC",
    fill = "Avg Difference"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



ggplot(df_velocities_gmwmx_and_mle, aes(x = time_gmwmx, y = time_mle)) +
  geom_point(size = 3) +
  # scale_color_viridis_c() +  # For continuous color gradient
  theme_minimal()


# Calculate the min and max values across both time variables
min_time <- max(1, min(df_velocities_gmwmx_and_mle$time_gmwmx, df_velocities_gmwmx_and_mle$time_mle, na.rm = TRUE))
max_time <- max(df_velocities_gmwmx_and_mle$time_gmwmx, df_velocities_gmwmx_and_mle$time_mle, na.rm = TRUE) + 1800
max_time <- 86400  # 24 hours in seconds
ggplot(df_velocities_gmwmx_and_mle, aes(x = time_gmwmx, y = time_mle)) +
  geom_point(size = 3) +
  scale_x_log10(
    limits = c(min_time, max_time),
    breaks = c(1, 10, 60, 300, 600, 1800, 3600, 10800, 18000, 86400), # Add relevant breaks
    labels = c("1 sec", "10 sec", "1 min", "5 min", "10 min", "30 min", "1 hr", "3 hr", "5 hr", "24 hr")
  ) +
  scale_y_log10(
    limits = c(min_time, max_time),
    breaks = c(1, 10, 60, 300, 600, 1800, 3600, 10800, 18000, 86400), # Add relevant breaks
    labels = c("1 sec", "10 sec", "1 min", "5 min", "10 min", "30 min", "1 hr", "3 hr", "5 hr", "24 hr")
  ) +
  theme_minimal() +
  labs(
    x = "Time (log scale)",
    y = "Time (log scale)"
  )
dim(df_velocities_gmwmx_and_mle)

sum(df_velocities_gmwmx_and_mle$time_gmwmx) / 60 / 60
sum(df_velocities_gmwmx_and_mle$time_mle) / 60 / 60 / 24
plot(df_velocities_gmwmx_and_mle$time_gmwmx, df_velocities_gmwmx_and_mle$time_mle, xlim=c(1,20000), ylim=c(500,20000), log="xy")
# colorer es deux cluster de maniere a ce qu 
# cluster 1 et 2 en moyenne
# representer le centre
# trait vertical et horitonzal
# mettre en minutes
# 3h 

# sur un netwrok en une nuit single processor
# peu pas faire 
# rtellement plus rapide, que si tu veux calculer pour toute les stations, alors tu peux lef aire en 250 H 
# personne fait ca
# toute les stations que network de 300 stations
# opens science


# graphs a faire
# 4 graphs - 
# 1 avec toutes les staitons
# 2 ) 4 rectangle un zoom sur les etat unis
# zoom sur sur un plus petit rectangle
# plus tu vas petits, dernier rectangle que 10 stations 
# que les points, deuxieme les fleches, troisieme les fleches et la couleur, le troisieme les fleche et le incertide
# 4 apnnels
# le niveau le plus petits 
# premier niveau tous le monde



# - faire 2 simu 
# - faire graph



# select une time serie qui 
df_velocities_gmwmx_and_mle %>% 
  dplyr::filter(relative_diff_estimated_std_beta > 5) %>% 
  filter(selected_model %in% c("wn_pl_rw")) %>% select()
# %>% filter()


# prend une station qui a une difference avec le mm modele
# identifie dans quel case
# parmi six modele
# trie tout les mdoele
# 2 groupe
# mle pas dapproximation
# 


# premier truc
# checker gmwmx
# si je prend un wn + pl ou wn + fl
# coverage
# prend bon modele
# deuxieme coverage avec un mauvais modele
# estiemr wn fl rw avec le gmwmx
# essayer avec le matern
# wn matern rw
# mm chose avec le MLE
# une fois tu mispecifie
# pas bcp de monte carlo
# 500 ou 1000
# file un modele mispecifier
# meme simulation ou le vrai modele c la marche aleatoire
# une methode qui va fonctionner et une qui fonttionen mal 
# notre methode qui fonctionne 
# si le MLE se trompe et prend un truc avec le RW 
# deuxieme temos : laisser le critere choisir et rajouter 
# comprend
# si c le MLE qui seclate all good
# si c le gmwmx, qui pète avec la marche alwatoire, alors la RW
# fixer le modele, simuler du modele, et estimer 100 fois le beta, et estimer le beta et regarder avec la variance que tu obtiens
# deux devrait a peu pres avoir le meme.
# avec la formule que tu utiliser avec les vrais parametres.
# le MLE complqiue a calculer, lent, on suspecte que il y a differente aprox qui font que sur lifnerence leffet peut etre tres important.
# si le MLE qui se plante, prend wn matern, mm simu tu laisse chacune des methode choisir les 6 modele
# 







# boxplot for proportion of missing
# ggplot(df_velocities_gmwmx_and_mle, aes(x = prop_missing, y = relative_diff_estimated_std_beta)) +
#   geom_point(size = 3) +
#   # scale_color_viridis_c() +  # For continuous color gradient
#   theme_minimal()


















# # filter
# id_to_remove = which(df_velocities_gmwmx_and_mle$std_beta_hat_trend %in% boxplot(df_velocities_gmwmx_and_mle$std_beta_hat_trend, plot=F)$out)
# df_velocities_gmwmx_and_mle2 = df_velocities_gmwmx_and_mle[-id_to_remove, ]

# make wide
df_estimated_velocities_gmwmx_and_mle_wide  = df_velocities_gmwmx_and_mle2  %>%
  dplyr::select(station_name, component, trend_gmwmx_scaled, std_trend_gmwmx_scaled,trend_mle_scaled, std_trend_mle_scaled ,latitude, longitude) %>%
  # group_by(station_name)%>%
  pivot_wider(
    names_from = component,
    values_from = c(trend_gmwmx_scaled, std_trend_gmwmx_scaled,trend_mle_scaled , std_trend_mle_scaled),
    names_sep = "_"
  ) %>% na.omit()







# # check how many times the 2 procedures elect te same models
# mean(df_all_results$selected_model == df_all_results$selected_model_aic)
# id_to_keep = which(df_all_results$selected_model == df_all_results$selected_model_aic)
# df_sub1 = df_all_results[id_to_keep, ]
# 
# 
# plot(df_sub1$n_with_missing_value, df_sub1$time_mle)
# plot(df_sub1$n_with_missing_value, df_sub1$time_gmwmx)



# df_test = df_all_results%>%dplyr::select(beta_hat_trend, beta_hat_trend_mle, std_beta_hat_trend, std_beta_hat_trend_mle, selected_model, selected_model_aic)
# boxplot(df_test$beta_hat_trend)
# boxplot(df_test$std_beta_hat_trend, df_test$std_beta_hat_trend_mle)
# id_to_remove = which(df_test$std_beta_hat_trend > .1)
# df_test = df_test[-id_to_remove,]
# plot(df_test$beta_hat_trend, df_test$beta_hat_trend_mle)
# plot(df_test$std_beta_hat_trend, df_test$std_beta_hat_trend_mle)
# 






length(unique(df_all_results$station_name))
library(tidyr)



sum(df_all_results$time_gmwmx) / 60 / 60

# structure obtained dataset
colnames(df_all_results)
length(unique(df_all_results$station_name))

# check uniqueness of colnames
length(unique(colnames(df_all_results))) == dim(df_all_results)[2]

# check distribution
boxplot(df_all_results$beta_hat_trend)
boxplot(df_all_results$std_beta_hat_trend)
boxplot(df_all_results$std_beta_hat_trend, outline = F)
# id to remove
quantile(df_all_results$std_beta_hat_trend)
id_to_remove = which(df_all_results$std_beta_hat_trend>1)
length(id_to_remove)
df_all_results_sub = df_all_results[-id_to_remove, ]
boxplot(df_all_results_sub$std_beta_hat_trend)
df_all_results2 = df_all_results_sub %>% dplyr::select(station_name,component, beta_hat_trend, std_beta_hat_trend )
df_all_result2_wide = pivot_wider(df_all_results2, names_from = component, values_from = c(beta_hat_trend, std_beta_hat_trend))
colnames(df_all_result2_wide)
df_all_result2_wide_scaled = df_all_result2_wide %>% mutate(
  beta_hat_trend_N_scaled =   beta_hat_trend_N* 365.25,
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


# compare withj solution from midas
df_midas = gmwmx2::download_estimated_velocities_ngl()
colnames(df_midas)


df_merge = dplyr::left_join(df_all_result2_wide_scaled,
                            df_midas, by="station_name")

# df_merge = df_all_result2_wide_scaled
colnames(df_merge)
range(df_merge$longitude)
df_merge$longitude <- ifelse(df_merge$longitude < -180,
                              df_merge$longitude + 360,
                              df_merge$longitude)


#rename
df_merge2 = df_merge%>% dplyr::rename(
  trend_gmwmx_dN_scaled = beta_hat_trend_N_scaled,
  trend_gmwmx_dE_scaled = beta_hat_trend_E_scaled,
  trend_gmwmx_dU_scaled = beta_hat_trend_V_scaled,
  std_trend_gmwmx_dN_scaled = std_beta_hat_trend_N_scaled,
  std_trend_gmwmx_dE_scaled = std_beta_hat_trend_E_scaled,
  std_trend_gmwmx_dU_scaled = std_beta_hat_trend_V_scaled
  
  
)


colnames(df_merge2)
boxplot(df_merge2$trend_gmwmx_dN_scaled)
boxplot(df_merge2$trend_gmwmx_dE_scaled)
boxplot(df_merge2$trend_gmwmx_dU_scaled)

boxplot(df_merge2$std_trend_gmwmx_dN_scaled)
boxplot(df_merge2$std_trend_gmwmx_dE_scaled)
boxplot(df_merge2$std_trend_gmwmx_dU_scaled)





save(df_merge2, file ="R/case_study_extended/merge_df.rda")

