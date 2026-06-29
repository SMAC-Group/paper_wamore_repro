rm(list=ls())


# pkg
library(dplyr)
library(magrittr)


load("R/new_simu_wn_flicker_w_missing/results/new_results_nov_dec_25_w_hector/results_n_3650_w_hector.rda")
df_3650 = df_all_results
load("R/new_simu_wn_flicker_w_missing/results/new_results_nov_dec_25_w_hector/results_n_5475_w_hector.rda")
df_5475 = df_all_results
load("R/new_simu_wn_flicker_w_missing/results/new_results_nov_dec_25_w_hector/results_n_7300_w_hector.rda")
df_7300 = df_all_results
load("R/new_simu_wn_flicker_w_missing/results/new_results_nov_dec_25_w_hector/results_n_9125_w_hector.rda")
df_9125 = df_all_results
load("R/new_simu_wn_flicker_w_missing/results/new_results_nov_dec_25_w_hector/results_n_10950_w_hector.rda")
df_10950 = df_all_results

# remove df all results
rm(df_all_results)
df = rbind(df_3650, df_5475, df_7300, df_9125, df_10950)



# verify seed
length(unique(df$seed)) == dim(df)[1]
# good!
# count throught each setting
df_count <- df %>%
  group_by( n, missing_mechanism) %>%
  summarise(count = length(unique(id_slurm)))
df_count
all(df_count$count == 1000)
alpha=.05
z_val = qnorm(1-alpha/2)

df$lower_ci_trend_gmwmx = df$trend_gmwmx- z_val * df$std_trend_gmwmx
df$upper_ci_trend_gmwmx = df$trend_gmwmx + z_val * df$std_trend_gmwmx

df$inside_ci_trend_gmwmx = dplyr::between(x = rep(unique(df$trend), dim(df)[1]), 
                                          left = df$lower_ci_trend_gmwmx,
                                          right = df$upper_ci_trend_gmwmx) 

df$length_ci_gmwmx = df$upper_ci_trend_gmwmx - df$lower_ci_trend_gmwmx



df$lower_ci_trend_mle = df$trend_mle- z_val * df$std_trend_mle
df$upper_ci_trend_mle = df$trend_mle + z_val * df$std_trend_mle

df$inside_ci_trend_mle = dplyr::between(x = rep(unique(df$trend), dim(df)[1]), 
                                          left = df$lower_ci_trend_mle,
                                          right = df$upper_ci_trend_mle) 

df$length_ci_gmwmx = df$upper_ci_trend_gmwmx - df$lower_ci_trend_gmwmx
df$length_ci_mle = df$upper_ci_trend_mle - df$lower_ci_trend_mle
df$ratio_length_ci_gmwmx_over_mle = df$length_ci_gmwmx / df$length_ci_mle





df_simu = df %>% group_by(missing_mechanism, n) %>% filter(missing_mechanism >=.6)%>%
  summarise(
    mean_time_gmwmx = mean(time_gmwmx, na.rm = TRUE),
    mean_time_mle = mean(time_mle, na.rm = TRUE),
    mean_trend_inside_ci_gmwmx = mean(inside_ci_trend_gmwmx, na.rm = TRUE),
    mean_trend_inside_ci_mle = mean(inside_ci_trend_mle, na.rm = TRUE),
    mean_length_ci_gmwmx = mean(length_ci_gmwmx, na.rm = TRUE),
    mean_length_ci_mle = mean(length_ci_mle, na.rm = TRUE),
    mean_ratio_length_ci_gmwmx_over_mle = mean(ratio_length_ci_gmwmx_over_mle, na.rm = TRUE),
    n_simu = length(unique(id_slurm))
  )%>% arrange(n, -missing_mechanism)



df_simu








# ---------------------------- heatmap for time


# -------------------------------------------------- HEATMAP FOR TIME

maxtime = max(c(df_simu$mean_time_gmwmx, df_simu$mean_time_mle))
mintime = min(c(df_simu$mean_time_gmwmx, df_simu$mean_time_mle))
maxtime
mintime

# 1sec 10 sec 30 sec 1mn 5min 10min 30min 1h 2h
vec_time = c(1, 5, 30, 60, 5*60, 10 * 60, 30*60, 60^2)
name_vec_time = c("1 s", "5 s","30 s", "1 m", "5 m", "10 m", "30 m", "1 h")

mycol=c(
  "#2e5c7b", "#5b8eb2", "#70a7cd", "#8cbee0",
  "#f4c7c3", "#e99a91", "#dd6d61", "#d14a3e"
  #, "#b73527"
)


# Function to interpolate between given anchor points
get_col <- function(x, vec_time, mycol) {
  
  # Convert hex to RGB
  rgb_mat <- grDevices::col2rgb(mycol)
  
  # Interpolate each channel separately
  r <- approx(vec_time, rgb_mat[1, ], xout = x, rule = 2)$y
  g <- approx(vec_time, rgb_mat[2, ], xout = x, rule = 2)$y
  b <- approx(vec_time, rgb_mat[3, ], xout = x, rule = 2)$y
  
  # Convert back to hex
  grDevices::rgb(r, g, b, maxColorValue = 255)
}

df_simu$col_time_gmwmx = get_col(x = df_simu$mean_time_gmwmx, vec_time = vec_time, mycol = mycol)
df_simu$col_time_mle = get_col(x = df_simu$mean_time_mle, vec_time = vec_time, mycol = mycol)


format_two_decimals <- function(x) {
  sprintf("%.2f", round(x, 2))
}

format_time <- function(sec) {
  out <- character(length(sec))
  
  for (i in seq_along(sec)) {
    s <- sec[i]
    
    if (s < 60) {

      # Rounded seconds only
      s_round <- round(s)
      out[i] <- sprintf("%2d s", s_round)
      
    } else if (s < 3600) {
      # Minutes + seconds
      m <- s %/% 60
      sec_rem <- round(s %% 60)
      out[i] <- sprintf("%2d m %2d s", m, sec_rem)
      
    } else {
      # Hours + minutes
      total_min <- round(s / 60)
      h <- total_min %/% 60
      m <- total_min %% 60
      out[i] <- sprintf("%2d h %2d m", h, m)
    }
  }
  
  return(out)
}


# format time
df_simu$mean_time_gmwmx_formatted =  format_time(df_simu$mean_time_gmwmx)
df_simu$mean_time_mle_formatted =  format_time(df_simu$mean_time_mle)





# start plot --------------------------------------------------
sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))

library(tikzDevice)

tikz(file  = "R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25/wn_fl_running_time.tex", width = 9.5, height = 6, standAlone = T)




mymat = matrix(c(1,1,2,3), nrow=2, byrow=TRUE)
layout(mymat, heights = c(.5, 2))
par(mar=c(0,0,0,0))
plot.new()
width <- .05                          # rectangle width
height <- .25                         # rectangle height
spacing <- 0.02                      # spacing between rectangles
n=length(mycol)
# Total width of all rectangles + spacings
total_width <- n*width + (n-1)*spacing  

# Offset to center horizontally
x_offset <- 0.5 - total_width/2  

# Draw rectangles centered
cex_label_legend=1.3
for (i in 1:n) {
  xleft  <- x_offset + (i-1)*(width+spacing)
  xright <- xleft + width
  rect(xleft, 0.5 - height/2, xright, 0.5 + height/2, 
       col=mycol[i], border="black")
  xcenter <- (xleft + xright)/2
  text(x = xcenter, y = 0.5 - height/2 - 0.15, name_vec_time[i], cex=cex_label_legend )
}
cex_main=2
text(x=.5, y=.8, "Average running time", cex=cex_main)

# first heatmap
# create empty plot
space_top_plot = 1.4
par(mar=c(4.5,6,space_top_plot,.5))
plot(1, type = "n", xlab = "", ylab = "", las=1,xaxt="n",yaxt="n", bty="n",
     # xaxt="n", yaxt="n",
     xlim = c(0.5, length(sample_size)+.5), 
     ylim = c(0.5, length(proportion_missingness)+.5))
cex_axis=1.6
line_x_axis = -0.9
line_y_axis = -0.7
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)
cex_lab=1.9
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Percentage of missingness", line=3.5, cex=cex_lab)


cex_value_text= 1.35
n_sample_size = length(sample_size)
n_proportion_missing = length(proportion_missingness)
col_border="grey80"
for(xi in 1:n_sample_size){
  for(yi in 1:n_proportion_missing){
    # find ratio
    # xi=1
    # yi=1
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_time_gmwmx)
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    # time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_gmwmx)
    time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_gmwmx_formatted)
    
    # text(x = xi, y = yi, round(time, 2))
    text(x = xi, y = yi, time, col="white", cex=cex_value_text)
    
  }
}

line_label = .2
cex_size_label_method = 1.8
mtext(text = "WAMORE", side =3, line = line_label, cex=cex_size_label_method)

# second heatmap
# par(mar=c(4.5,5,space_top_plot,1))
plot(1, type = "n", xlab = "", ylab = "", las=1,
     xaxt="n", yaxt="n",bty="n",
     xlim = c(0.5, length(sample_size)+.5),
     ylim = c(0.5, length(proportion_missingness)+.5))
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Percentage of missingness", line=3.5, cex=cex_lab)


n_sample_size = length(sample_size)
n_proportion_missing = length(proportion_missingness)
for(xi in 1:n_sample_size){
  for(yi in 1:n_proportion_missing){
    # find ratio
    # xi=1
    # yi=1
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_time_mle)
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    # time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_mle)

    # text(x = xi, y = yi, round(time, 2))
    time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_mle_formatted)

    text(x = xi, y = yi, time, col="white", cex=cex_value_text)
  }
}
mtext(text = "MLE", side =3, line = line_label, cex=cex_size_label_method)




dev.off()
# 


#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25' R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25/wn_fl_running_time.tex")






# ------------------------------ heatmap for type 1 error


# first we compute the bounds
alpha=.05 # that s the level at which we are interested in
beta = .05
nsim =1000
bounds = c(-qnorm(1-beta/2), qnorm(1-beta/2)) * sqrt(alpha * (1 - alpha) / nsim) + alpha

df_simu$inside_bounds = dplyr::between(1-df_simu$mean_trend_inside_ci_gmwmx, left = bounds[1], right = bounds[2])
df_simu$inside_bounds



range(c( 1-df_simu$mean_trend_inside_ci_gmwmx))

df_simu$type_1_error_gmwmx = 1-df_simu$mean_trend_inside_ci_gmwmx
df_simu$type_1_error_mle = 1-df_simu$mean_trend_inside_ci_mle
range(df_simu$type_1_error_gmwmx)
.05 - bounds[1]
bounds[2] - .05

# do graph
step= (bounds[2]-bounds[1])/4



type_1_error_val = seq(bounds[1]-3*step,.095, by=step ) *100
type_1_error_val
length(type_1_error_val)


# cols <- c("#C8DEFF", "#D6E6FF","white", "#FFD6E0", "#FFC9C9", "#FCA6A6", "#F46D5D", "#D9483A", "#990000")
# mycol <- c( "#b9ceed", "#D6E6FF", "white", "#FFD6E0", "#FFC9C9",
#           "#F08080", "#E85C5C", "#C9302C", "#800000")

mycol = c("#003F8C" ,"#1F5FBF" ,"#4A90E2","#E8F0FF", "#F1F6FF", "#FFFFFF", "#FFF0F3", "#FFE4E8",  "#E46363","#EF3B2C", "#CB181D", "#A50F15")

length(mycol) == length(type_1_error_val)
# RColorBrewer::brewer.pal(9,"Reds")

df_simu$col_type_1_error_gmwmx = get_col(x = df_simu$type_1_error_gmwmx *100, vec_time = type_1_error_val, mycol = mycol)
df_simu$col_type_1_error_mle = get_col(x = df_simu$type_1_error_mle*100, vec_time = type_1_error_val, mycol = mycol)





# start plot --------------------------------------------------

tikz(file  = "R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25/wn_fl_type_1_error.tex", width = 9, height = 6, standAlone = T)

# cex_value_text=1.2
# dev.off()


sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))

mymat = matrix(c(1,1,2,3), nrow=2, byrow=TRUE)
layout(mymat, heights = c(.6, 2))
par(mar=c(0,0,0,0))
plot.new()
width <- .05                          # rectangle width
height <- .25                         # rectangle height
spacing <- 0.02                      # spacing between rectangles
n=length(mycol)
# Total width of all rectangles + spacings
total_width <- n*width + (n-1)*spacing  

# Offset to center horizontally
x_offset <- 0.5 - total_width/2  
first_rect = 4
last_rec = 8
x_start_grey_rectangle = x_offset + ((first_rect-1)*width + (first_rect-2)*spacing)+spacing/2
x_end_grey_rectangle = x_offset + ((last_rec)*width + (last_rec-1)*spacing) + spacing/2

# first_pos_left <- x_offset + width + spacing
# first4_right <- x_offset + (5*width + 4*spacing)

# draw grey background rectangle (slightly taller so border is visible)
rect(x_start_grey_rectangle, 0.5 - height/2 - 0.02,
     x_end_grey_rectangle, 0.5 + height/2 + 0.02,
     col = "grey60", border = NA)

# Draw rectangles centered
# cex_value_legend = 1.3
for (i in 1:n) {
  # i=3
  xleft  <- x_offset + (i-1)*(width+spacing)
  xright <- xleft + width
  rect(xleft, 0.5 - height/2, xright, 0.5 + height/2, 
       col=mycol[i], border="black")
  xcenter <- (xleft + xright)/2
  text(x = xcenter, y = 0.5 - height/2 - 0.15, paste0(format_two_decimals(type_1_error_val[i]), "\\%"), cex=cex_label_legend)
}
# cex_main=1.8
text(x=.5, y=.9, "Type I error", cex=cex_main)
cex_annotation = 1
text(x=.47, y=.72, "95\\% Simulation error tolerance", cex=cex_annotation, col="grey40")

# first heatmap
# create empty plot
# vert_dist=1
par(mar=c(4.5,6,space_top_plot,.5))
plot(1, type = "n", xlab = "", ylab = "", las=1,xaxt="n",yaxt="n", bty="n",
     # xaxt="n", yaxt="n",
     xlim = c(0.5, length(sample_size)+.5), 
     ylim = c(0.5, length(proportion_missingness)+.5))
# cex_axis=1.3
line_x_axis = -0.7
line_y_axis = -0.7
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)
# cex_lab=1.6
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Percentage of missingness", line=3.5, cex=cex_lab)

n_sample_size = length(sample_size)
n_proportion_missing = length(proportion_missingness)
col_border="grey80"
for(xi in 1:n_sample_size){
  for(yi in 1:n_proportion_missing){
    # find ratio
    # xi=1
    # yi=1
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_type_1_error_gmwmx)
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    type_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_gmwmx)
    text(x = xi, y = yi,format_two_decimals(type_error*100) , col="black", cex  = cex_value_text)
  }
}

# line_label = .2
# cex_size_label_method = 1.5
mtext(text = "WAMORE", side =3, line = line_label, cex=cex_size_label_method)


# second heatmap
# par(mar=c(4.5,3.5,space_top_plot,2))
plot(1, type = "n", xlab = "", ylab = "", las=1,
     xaxt="n", yaxt="n",bty="n",
     xlim = c(0.5, length(sample_size)+.5),
     ylim = c(0.5, length(proportion_missingness)+.5))

axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)

mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Percentage of missingness", line=3.5, cex=cex_lab)


n_sample_size = length(sample_size)
n_proportion_missing = length(proportion_missingness)
for(xi in 1:n_sample_size){
  for(yi in 1:n_proportion_missing){
    # find ratio
    # xi=1
    # yi=1
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_type_1_error_mle)
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    type_1_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_mle)

    text(x = xi, y = yi, format_two_decimals(type_1_error*100), col="black", cex  = cex_value_text)
  }
}
mtext(text = "MLE", side =3, line = line_label,cex=cex_size_label_method)





dev.off()
# 


#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25' R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25/wn_fl_type_1_error.tex")










# ------------------------------------------ One heatmap for the ratio of length of confidence intervals
tikz(file  = "R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25/wn_fl_ratio_length_ci.tex", width = 6, height = 6, standAlone = T)



sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365

range_ratio_over_all_settings = range(df_simu$mean_ratio_length_ci_gmwmx_over_mle, na.omit=T)

# mymat = matrix(c(1), nrow=1, byrow=TRUE)
# layout(mymat, heights = c(1))
# par(mar=c(0,0,0,0))
# plot.new()
# width <- .05                          # rectangle width
# height <- .25                         # rectangle height
# spacing <- 0.02                      # spacing between rectangles
# n=length(mycol)
# # Total width of all rectangles + spacings
# total_width <- n*width + (n-1)*spacing  
# 
# # Offset to center horizontally
# x_offset <- 0.5 - total_width/2  
# first_rect = 4
# last_rec = 8
# x_start_grey_rectangle = x_offset + ((first_rect-1)*width + (first_rect-2)*spacing)+spacing/2
# x_end_grey_rectangle = x_offset + ((last_rec)*width + (last_rec-1)*spacing) + spacing/2


# draw grey background rectangle (slightly taller so border is visible)
# rect(x_start_grey_rectangle, 0.5 - height/2 - 0.02,
#      x_end_grey_rectangle, 0.5 + height/2 + 0.02,
#      col = "grey60", border = NA)

# Draw rectangles centered
# cex_value_legend = 1.3
# for (i in 1:n) {
#   # i=3
#   xleft  <- x_offset + (i-1)*(width+spacing)
#   xright <- xleft + width
#   rect(xleft, 0.5 - height/2, xright, 0.5 + height/2, 
#        col=mycol[i], border="black")
#   xcenter <- (xleft + xright)/2
#   text(x = xcenter, y = 0.5 - height/2 - 0.15, paste0(format_two_decimals(type_1_error_val[i]), "\\%"), cex=cex_label_legend)
# }
# cex_main=1.8
# text(x=.5, y=.9, "Type 1 error", cex=cex_main)
# cex_annotation = 1
# text(x=.47, y=.72, "95\\% Simulation error tolerance", cex=cex_annotation, col="grey40")

# first heatmap
# create empty plot
# vert_dist=1
par(mar=c(4.5,6,4,.5))
plot(1, type = "n", xlab = "", ylab = "", las=1,xaxt="n",yaxt="n", bty="n",
     # xaxt="n", yaxt="n",
     xlim = c(0.5, length(sample_size)+.5), 
     ylim = c(0.5, length(proportion_missingness)+.5))
# cex_axis=1.3
line_x_axis = -0.7
line_y_axis = -0.7
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)
# cex_lab=1.6
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Percentage of missingness", line=3.5, cex=cex_lab)

n_sample_size = length(sample_size)
n_proportion_missing = length(proportion_missingness)
col_border="grey80"
for(xi in 1:n_sample_size){
  for(yi in 1:n_proportion_missing){
    # find ratio
    # xi=1
    # yi=1
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    # col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_type_1_error_gmwmx)
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col="white", border = col_border)
    ratio = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_ratio_length_ci_gmwmx_over_mle)
    text(x = xi, y = yi,round(ratio, digits = 3), col="black", cex  = cex_value_text)
  }
}

# line_label = .2
# cex_size_label_method = 1.5
line_label = 2
mtext(text = "Median ratio of the length of CI", side =3, line = line_label, cex=cex_size_label_method)
line_label_2 = .5
cex_size_label_method_2 = 1.3
mtext(text = "(WAMORE over MLE)", side =3, line = line_label_2, cex=cex_size_label_method_2)




dev.off()


#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25/' R/new_simu_wn_flicker_w_missing/img/new_img_nov_dec_25/wn_fl_ratio_length_ci.tex")


