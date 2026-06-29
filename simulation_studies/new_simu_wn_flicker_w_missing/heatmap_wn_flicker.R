rm(list=ls())


library(dplyr)
load("R/new_simu_wn_flicker_w_missing/results/new_simu_gmwmx_wn_fl_w_missing_2025-11-01_10-48-16.436435.rda")
unique(df_all_results$n)
unique(df_all_results$pstar)
df_all_results = df_all_results %>% arrange(-missing_mechanism, id_slurm)

# count results
df_count <- df_all_results %>%
  group_by( n, missing_mechanism) %>%
  summarise(count = length(unique(id_slurm)))
df_count


# compute empirical coverage
alpha=.05
z_val = qnorm(1-alpha/2)

df_all_results$lower_ci_trend_gmwmx = df_all_results$trend_gmwmx- z_val * df_all_results$std_trend_gmwmx
df_all_results$upper_ci_trend_gmwmx = df_all_results$trend_gmwmx + z_val * df_all_results$std_trend_gmwmx

df_all_results$inside_ci_trend_gmwmx = dplyr::between(x = rep(unique(df_all_results$trend), dim(df_all_results)[1]), 
                                                      left = df_all_results$lower_ci_trend_gmwmx,
                                                      right = df_all_results$upper_ci_trend_gmwmx) 

df_all_results$length_ci_gmwmx = df_all_results$upper_ci_trend_gmwmx - df_all_results$lower_ci_trend_gmwmx

# for MLE
df_all_results$lower_ci_trend_mle = df_all_results$trend_mle- z_val * df_all_results$std_trend_mle
df_all_results$upper_ci_trend_mle = df_all_results$trend_mle + z_val * df_all_results$std_trend_mle

df_all_results$inside_ci_trend_mle = dplyr::between(x = rep(unique(df_all_results$trend), dim(df_all_results)[1]), 
                                                    left = df_all_results$lower_ci_trend_mle,
                                                    right = df_all_results$upper_ci_trend_mle) 

df_all_results$length_ci_mle = df_all_results$upper_ci_trend_mle - df_all_results$lower_ci_trend_mle
df_all_results$ratio_length_ci_gmwmx_over_mle = df_all_results$length_ci_gmwmx / df_all_results$length_ci_mle

# obtain mean time and mean ci per combination of missing mechanism and sample size
df_simu = df_all_results %>% group_by(missing_mechanism, n) %>% filter(missing_mechanism >=.6)%>%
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






# -------------------------------------------------- HEATMAP FOR TIME

maxtime = max(c(df_simu$mean_time_gmwmx, df_simu$mean_time_mle))
mintime = min(c(df_simu$mean_time_gmwmx, df_simu$mean_time_mle))
maxtime
mintime

df_simu


# Function to interpolate between given anchor points
get_col <- function(x, vec_time, mycol) {
  # Initialize output with NA
  out <- rep(NA, length(x))
  
  # Positions that are not NA
  valid <- !is.na(x)
  
  if (any(valid)) {
    # Convert hex to RGB
    rgb_mat <- grDevices::col2rgb(mycol)
    
    # Interpolate each channel separately
    r <- approx(vec_time, rgb_mat[1, ], xout = x[valid], rule = 2)$y
    g <- approx(vec_time, rgb_mat[2, ], xout = x[valid], rule = 2)$y
    b <- approx(vec_time, rgb_mat[3, ], xout = x[valid], rule = 2)$y
    
    # Convert back to hex
    out[valid] <- grDevices::rgb(r, g, b, maxColorValue = 255)
  }
  
  out
}




# 1sec 10 sec 30 sec 1mn 5min 10min 30min 1h 2h
vec_time = c(1, 5, 30, 60, 5*60, 10 * 60, 30*60, 60^2)
name_vec_time = c("1 s", "5 s","30 s", "1 m", "5 m", "10 m", "30 m", "1 h")

mycol1=c(
  "#2e5c7b", "#5b8eb2", "#70a7cd", "#8cbee0",
  "#f4c7c3", "#e99a91", "#dd6d61", "#d14a3e", "#b73527"
)
mypal = colorRampPalette(mycol1)
mycol=mypal(length(vec_time))


df_simu$col_time_gmwmx = get_col(x = df_simu$mean_time_gmwmx, vec_time = vec_time, mycol = mycol)
df_simu$col_time_mle = get_col(x = df_simu$mean_time_mle, vec_time = vec_time, mycol = mycol)


# -------------------- format time
# format_time <- function(sec) {
#   out <- character(length(sec))
#   
#   for (i in seq_along(sec)) {
#     s <- sec[i]
#     
#     if (s < 60) {
#       # Seconds + deciseconds
#       s_int <- floor(s)
#       ds <- round((s - s_int) * 10)  # deciseconds
#       if (ds == 0) {
#         out[i] <- sprintf("%d s", s_int)
#       } else {
#         out[i] <- sprintf("%d s %d ds", s_int, ds)
#       }
#       
#     } else if (s < 3600) {
#       # Minutes + seconds
#       m <- s %/% 60
#       sec_rem <- round(s %% 60)
#       if (sec_rem == 0) {
#         out[i] <- sprintf("%d m", m)
#       } else {
#         out[i] <- sprintf("%d m %d s", m, sec_rem)
#       }
#       
#     } else {
#       # Hours + minutes (seconds ignored, rounded to nearest minute)
#       total_min <- round(s / 60)
#       h <- total_min %/% 60
#       m <- total_min %% 60
#       if (m == 0) {
#         out[i] <- sprintf("%d h", h)
#       } else {
#         out[i] <- sprintf("%d h %d m", h, m)
#       }
#     }
#   }
#   
#   return(out)
# }
format_time <- function(sec) {
  out <- character(length(sec))
  
  # Identify non-NA positions
  valid <- !is.na(sec)
  
  if (any(valid)) {
    s_valid <- sec[valid]
    
    # Seconds + deciseconds
    idx_s <- s_valid < 60
    if (any(idx_s)) {
      s_int <- floor(s_valid[idx_s])
      ds <- round((s_valid[idx_s] - s_int) * 10)
      out[valid][idx_s] <- ifelse(ds == 0,
                                  sprintf("%d s", s_int),
                                  sprintf("%d s %d ds", s_int, ds))
    }
    
    # Minutes + seconds
    idx_m <- s_valid >= 60 & s_valid < 3600
    if (any(idx_m)) {
      m <- s_valid[idx_m] %/% 60
      sec_rem <- round(s_valid[idx_m] %% 60)
      out[valid][idx_m] <- ifelse(sec_rem == 0,
                                  sprintf("%d m", m),
                                  sprintf("%d m %d s", m, sec_rem))
    }
    
    # Hours + minutes
    idx_h <- s_valid >= 3600
    if (any(idx_h)) {
      total_min <- round(s_valid[idx_h] / 60)
      h <- total_min %/% 60
      m <- total_min %% 60
      out[valid][idx_h] <- ifelse(m == 0,
                                  sprintf("%d h", h),
                                  sprintf("%d h %d m", h, m))
    }
  }
  
  return(out)
}

# format time
df_simu$mean_time_mle_formatted =  format_time(df_simu$mean_time_mle)
df_simu$mean_time_gmwmx_formatted =  format_time(df_simu$mean_time_gmwmx)






# start plot --------------------------------------------------

library(tikzDevice)

tikz(file  = "R/new_simu_wn_flicker_w_missing/img/wn_flicker_running_time.tex", width = 9, height = 6, standAlone = T)

sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))

col_border="grey80"
cex_value_text=1.2


mymat = matrix(c(1,1,2,3), nrow=2, byrow=TRUE)
layout(mymat, heights = c(.7, 2.2))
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

cex_label_legend = 1.4
# Draw rectangles centered
for (i in 1:n) {
  # if(i==n){
  #   xleft  <- x_offset + (i-1)*(width+spacing)
  #   xright <- xleft + width
  #   rect(
  #     xleft = xleft,
  #     ybottom = 0.5 - height/2,
  #     xright = xright,
  #     ytop = 0.5 + height/2,
  #     density = 15, # Number of lines per inch
  #     angle = 45,   # Angle of the lines (45 degrees for diagonal)
  #     border = "black",
  #     col = "black" # You can specify a fill color here, or leave it NA for no fill
  #   )
  #   xcenter <- (xleft + xright)/2
  #   text(x = xcenter, y = 0.5 - height/2 - 0.25, "Not \n evaluated", cex=cex_label_legend)
  # }
  # else{
    
  # }
  xleft  <- x_offset + (i-1)*(width+spacing)
  xright <- xleft + width
  rect(xleft, 0.5 - height/2, xright, 0.5 + height/2, 
       col=mycol[i], border="black")
  xcenter <- (xleft + xright)/2
  text(x = xcenter, y = 0.5 - height/2 - 0.2, name_vec_time[i], cex=cex_label_legend)
  
}
cex_main=2
text(x=.5, y=.8, "Average running time", cex=cex_main)

# first heatmap
# create empty plot
val_up_dist = 1
par(mar=c(4.5,6,val_up_dist,2))
plot(1, type = "n", xlab = "", ylab = "", las=1,xaxt="n",yaxt="n", bty="n",
     # xaxt="n", yaxt="n",
     xlim = c(0.5, length(sample_size)+.5), 
     ylim = c(0.5, length(proportion_missingness)+.5))
cex_axis=1.6
line_x_axis = -0.9
line_y_axis = -0.7
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)
# cex_size_label_method = 1.5

cex_lab=1.9
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Proportion of missing \\%", line=3.5, cex=cex_lab)

n_sample_size = length(sample_size)
n_proportion_missing = length(proportion_missingness)

for(xi in 1:n_sample_size){
  for(yi in 1:n_proportion_missing){
    # find ratio
    # xi=1
    # yi=1
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_time_gmwmx)
    if(length(col_setting)!= 0){
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      
    }
    # time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_gmwmx)
    # text(x = xi, y = yi, round(time, 2))
    time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_gmwmx_formatted)
    if(length(time)!=0){
      text(x = xi, y = yi, time, col="white", cex= cex_value_text)
    }
    
  }
}

line_label = .2
cex_size_label_method = 1.8
mtext(text = "GMWMX", side =3, line = line_label, cex=cex_size_label_method)


par(mar=c(4.5,4,val_up_dist,2))
plot(1, type = "n", xlab = "", ylab = "", las=1,xaxt="n",yaxt="n", bty="n",
     # xaxt="n", yaxt="n",
     xlim = c(0.5, length(sample_size)+.5),
     ylim = c(0.5, length(proportion_missingness)+.5))

axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Proportion of missing \\%", line=3.5, cex=cex_lab)

n_sample_size = length(sample_size)
n_proportion_missing = length(proportion_missingness)
col_border="grey80"
for(xi in 1:n_sample_size){
  for(yi in 1:n_proportion_missing){
    # find ratio
    # xi=5
    # yi=9
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_time_mle)
    if(!is.na(col_setting)){
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      
    }
    
    time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_mle_formatted)
    if(!is.na(time)){
      text(x = xi, y = yi, time, col="white", cex= cex_value_text)
    }
  }
}

line_label = .2
mtext(text = "MLE", side =3, line = line_label, cex=cex_size_label_method)





dev.off()



#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_flicker_w_missing/img' R/new_simu_wn_flicker_w_missing/img/wn_flicker_running_time.tex")








# ---------------------------------------------- TYPE I error




format_two_decimals <- function(x) {
  sprintf("%.2f", round(x, 2))
}



# ---------------------------------- HEATMAP OF ERROR TYPE 1

range(c( 1-df_simu$mean_trend_inside_ci_gmwmx, 1-df_simu$mean_trend_inside_ci_mle))


# nsim <- 500
# nominal_alpha = .05
# alpha_bonferoni = .05 / (length(sample_size_in_year) * length(proportion_missingness))
# compute the simulation error bounds
# bounds = nominal_alpha + c(-1,1)* qnorm(1-alpha_bonferoni/2) * sqrt((nominal_alpha * (1 - nominal_alpha)) / nsim)


# compute bounds 
B = 500
nsetting = 1
nsimu=100000
alpha=.05
mymat = matrix(NA, ncol=nsimu, nrow = 2)
for( i in seq(nsimu)){
  y = rbinom(n = nsetting, size = B, prob = alpha) / B
  mymat[,i] = range(y)
}
beta = .05
bounds = c(quantile(mymat[1,], probs = c(beta/2)), quantile(mymat[2,], probs = c(1-beta/2)))
bounds

# nominal_alpha + c(-1,1)* qnorm(1-nominal_alpha/2) * sqrt((nominal_alpha * (1 - nominal_alpha)) / nsim)
df_simu$type_1_error_gmwmx = 1-df_simu$mean_trend_inside_ci_gmwmx
df_simu$type_1_error_mle = 1-df_simu$mean_trend_inside_ci_mle
# range(df_simu$type_1_error_gmwmx, df_simu$type_1_error_mle)
# check if any outside of bounds
dplyr::between(df_simu$type_1_error_gmwmx, left = bounds[1], right = bounds[2])
dplyr::between(df_simu$type_1_error_mle, left = bounds[1], right = bounds[2])

# do graph
step= (bounds[2]-bounds[1])/4

# get max
max_type_1_error = max(c(df_simu$type_1_error_gmwmx, df_simu$type_1_error_mle))
min_type_1_error = min(c(df_simu$type_1_error_gmwmx, df_simu$type_1_error_mle))
max_type_1_error
min_type_1_error
# type_1_error_val = seq(bounds[1],max_type_1_error, by=step ) *100
type_1_error_val = seq(1.3, to = 8.9, by=step*100)
mycol_pal <- c(
  "#1B4F72",  # deep navy blue
  "#2874A6",  # medium blue
  "#7FB3D5",  # soft blue (paler)
  "#D6EAF8",  # very pale blue
  "#F9EBEE",  # very light pinkish white
  "#F5C6D0",  # pale pink
  "#F2A7B3",  # soft pink
  "#E57373",  # coral red
  "#922B21"   # dark red
)

# Create a palette function
# pal_fun <- colorRampPalette(mycol)

# Example: generate 20 colors
# mycol_pal <- pal_fun(length(type_1_error_val))



df_simu$col_type_1_error_gmwmx = get_col(x = df_simu$type_1_error_gmwmx *100, vec_time = type_1_error_val, mycol = mycol_pal)
df_simu$col_type_1_error_mle = get_col(x = df_simu$type_1_error_mle*100, vec_time = type_1_error_val, mycol = mycol_pal)



# start plot --------------------------------------------------

tikz(file  = "R/new_simu_wn_flicker_w_missing/img/wn_flicker_type_1_error.tex", width = 9, height = 6, standAlone = T)





sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))

mymat = matrix(c(1,1,2,3), nrow=2, byrow=TRUE)
mymat
layout(mymat, heights = c(.7, 2))
par(mar=c(0,0,0,0))
plot.new()
width <- .05                          # rectangle width
height <- .25                         # rectangle height
spacing <- 0.02                      # spacing between rectangles
n=length(mycol_pal)
# Total width of all rectangles + spacings
total_width <- n*width + (n-1)*spacing  

# check number of values for type 1 error that are inside the bounds
# n_values_inside_bounds = sum(dplyr::between(x = type_1_error_val/100, left = bounds[1], right = bounds[2]))
n_values_inside_bounds = 7
# Offset to center horizontally
x_offset <- 0.5 - total_width/2  
first_inside_left  <- x_offset + spacing+ width
first_inside_right <- x_offset + (n_values_inside_bounds*width + (n_values_inside_bounds-1)*spacing)

# draw grey background rectangle (slightly taller so border is visible)
rect((first_inside_left+width+spacing) - 0.005, 0.5 - height/2 - 0.02,
     first_inside_right + 0.005, 0.5 + height/2 + 0.02,
     col = "grey60", border = NA)

# Draw rectangles centered
for (i in 1:n) {
  
  # if(i==n){
  #   xleft  <- x_offset + (i-1)*(width+spacing)
  #   xright <- xleft + width
  #   rect(
  #     xleft = xleft,
  #     ybottom = 0.5 - height/2,
  #     xright = xright,
  #     ytop = 0.5 + height/2,
  #     density = 15, # Number of lines per inch
  #     angle = 45,   # Angle of the lines (45 degrees for diagonal)
  #     border = "black",
  #     col = "black" # You can specify a fill color here, or leave it NA for no fill
  #   )
  #   xcenter <- (xleft + xright)/2
  #   text(x = xcenter, y = 0.5 - height/2 - 0.2, "Not \n evaluated", cex=1.1)
  # }else{
    xleft  <- x_offset + (i-1)*(width+spacing)
    xright <- xleft + width
    rect(xleft, 0.5 - height/2, xright, 0.5 + height/2, 
         col=mycol_pal[i], border="black")
    xcenter <- (xleft + xright)/2
    text(x = xcenter, y = 0.5 - height/2 - 0.2, paste0(format_two_decimals(type_1_error_val[i]), "\\%"), cex=cex_label_legend)
    
  # }
  
  
}
bounds
# cex_main=1.3
text(x=.5, y=.85, "Type 1 error", cex=cex_main)
cex_annotation = 1
text(x=.5, y=.72, "95\\% Simulation error tolerance", cex=cex_annotation, col="grey40")
# first heatmap
# create empty plot
dist_above_plot = 1.4
par(mar=c(4.3,6,dist_above_plot,2))
plot(1, type = "n", xlab = "", ylab = "", las=1,xaxt="n",yaxt="n", bty="n",
     # xaxt="n", yaxt="n",
     xlim = c(0.5, length(sample_size)+.5), 
     ylim = c(0.5, length(proportion_missingness)+.5))
cex_axis=1.3

line_x_axis=-0.7
line_y_axis=-0.7
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis, line=line_y_axis)
# cex_lab=1.6
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Proportion of missing \\%", line=3.5, cex=cex_lab)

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
    
    if(!is.na(col_setting)){
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      
    }    
    type_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_gmwmx)
    if(!is.na(type_error)){
      text(x = xi, y = yi,format_two_decimals(type_error*100), col="white", cex= cex_value_text)
    }
  }
}
# rect(
#   xleft = 4.5,
#   ybottom = 7.5,
#   xright = 5.5,
#   ytop = 9.5,
#   density = 15, # Number of lines per inch
#   angle = 45,   # Angle of the lines (45 degrees for diagonal)
#   border = col_border,
#   col = "black" # You can specify a fill color here, or leave it NA for no fill
# )
line_label = .2
# cex_method = 1.5
mtext(text = "GMWMX", side =3, line = line_label, cex = cex_method)

# second heatmap
# par(mar=c(4.3,4.5,.5,2))
plot(1, type = "n", xlab = "", ylab = "", las=1,
     xaxt="n", yaxt="n",bty="n",
     xlim = c(0.5, length(sample_size)+.5),
     ylim = c(0.5, length(proportion_missingness)+.5))
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis, line=line_y_axis)

mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Proportion of missing \\%", line=3.5, cex=cex_lab)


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
    if(!is.na(col_setting)){
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      
    }
    
    
    type_1_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_mle)
    
    if(!is.na(type_1_error)){
      text(x = xi, y = yi, format_two_decimals(type_1_error*100), col="white", cex= cex_value_text)
    }
  }
}
mtext(text = "MLE", side =3, line = line_label, cex = cex_method)

dev.off()



#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_flicker_w_missing/img/' R/new_simu_wn_flicker_w_missing/img/wn_flicker_type_1_error.tex")






