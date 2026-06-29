rm(list=ls())


# load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/new_simu_gmwmx_wn_matern_rw_w_missing__2025-12-04_09-58-56.255509.rda")
# df_sub = df_all_results%>% filter(n == 7300)
# df_all_results=df_sub
# save(df_all_results, file="R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/n_7300_w_mle.rda")

library(dplyr)
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/n_3650_w_mle.rda")
df_3650 = df_all_results
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/n_5475_w_mle.rda")
df_5475 = df_all_results
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/n_7300_w_mle.rda")
df_7300 = df_all_results
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/n_9125_w_mle.rda")
df_9125 = df_all_results
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/n_10950_w_mle.rda")
df_10950 = df_all_results
# also load the settings with only the gmwmx
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/new_simu_gmwmx_wn_matern_rw_w_missing__2025-12-08_15-55-12.254477.rda")
df_gmwmx_only = df_all_results
rm(df_all_results)
# other setting only gmwmx
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/new_simu_gmwmx_wn_matern_rw_w_missing__2025-12-08_16-38-53.919295.rda")
df_gmwmx_only_2 = df_all_results

df = rbind(df_3650, df_5475, df_7300, df_9125, df_10950)
df = dplyr::bind_rows(df, df_gmwmx_only)
df = dplyr::bind_rows(df, df_gmwmx_only_2)
df = df%>% arrange(n, missing_mechanism, id_slurm)


# add setting 20-25-30 years with mle and gmwmx computed but only on 5 simulation
load("R/new_simu_wn_matern_rw_w_missing/results/new_results_nov_dec_25/only_gmwmx_large_sample_high_missing.rda")
df = dplyr::bind_rows(df, df_all_results)






# count throught each setting
df_count <- df %>%
  group_by( n, missing_mechanism) %>%
  summarise(count = length(unique(id_slurm)))
df_count
all(df_count$count==1000)
unique(df_count$count)
# verify seed
length(unique(df$seed)) == dim(df)[1]
# good!


alpha=.05
z_val = qnorm(1-alpha/2)

df$lower_ci_trend_gmwmx = df$trend_gmwmx- z_val * df$std_trend_gmwmx
df$upper_ci_trend_gmwmx = df$trend_gmwmx + z_val * df$std_trend_gmwmx

df$inside_ci_trend_gmwmx = dplyr::between(x = rep(unique(df$trend), dim(df)[1]), 
                                          left = df$lower_ci_trend_gmwmx,
                                          right = df$upper_ci_trend_gmwmx) 
df$length_ci_gmwmx = df$upper_ci_trend_gmwmx - df$lower_ci_trend_gmwmx



# for mle
df$lower_ci_trend_mle = df$trend_mle- z_val * df$std_trend_mle
df$upper_ci_trend_mle = df$trend_mle + z_val * df$std_trend_mle

df$inside_ci_trend_mle = dplyr::between(x = rep(unique(df$trend), dim(df)[1]), 
                                        left = df$lower_ci_trend_mle,
                                        right = df$upper_ci_trend_mle) 

df$length_ci_gmwmx = df$upper_ci_trend_gmwmx - df$lower_ci_trend_gmwmx
df$length_ci_mle = df$upper_ci_trend_mle - df$lower_ci_trend_mle

# ratio
df$ratio_length_ci_gmwmx_over_mle = df$length_ci_gmwmx / df$length_ci_mle


# inspect the length of ci for setting n 3650 and missing 0.6
df_simu = df %>% group_by(missing_mechanism, n) %>% filter(missing_mechanism >=.6)%>%
  summarise(
    mean_time_gmwmx = mean(time_gmwmx, na.rm = TRUE),
    mean_time_mle = mean(time_mle, na.rm = TRUE),
    mean_trend_inside_ci_gmwmx = mean(inside_ci_trend_gmwmx, na.rm = TRUE),
    mean_trend_inside_ci_mle = mean(inside_ci_trend_mle, na.rm = TRUE),
    mean_length_ci_gmwmx = mean(length_ci_gmwmx, na.rm = TRUE),
    mean_length_ci_mle = mean(length_ci_mle, na.rm = TRUE),
    median_ratio_length_ci_gmwmx_over_mle = median(ratio_length_ci_gmwmx_over_mle, na.rm = TRUE),
    n_simu = length(unique(id_slurm))
  )%>% arrange(n, -missing_mechanism)


df_simu
# simulation error


# ---------------------------- heatmap for time


# -------------------------------------------------- HEATMAP FOR TIME

maxtime = max(c(df_simu$mean_time_gmwmx, df_simu$mean_time_mle), na.rm = T)
mintime = min(c(df_simu$mean_time_gmwmx, df_simu$mean_time_mle), na.rm = T)
maxtime
mintime

# 1sec 10 sec 30 sec 1mn 5min 10min 30min 1h 2h
vec_time = c(1, 5, 30, 60, 5*60, 10 * 60, 30*60, 60^2,2*60^2 , 4 * 60^2, 8 * 60^2, 12 * 60^2)
name_vec_time = c("1 s", "5 s","30 s", "1 m", "5 m", "10 m", "30 m", "1 h", "2 h", "4 h", "8 h", "12 h")

# mycol=c(
#   "#2e5c7b", "#5b8eb2", "#70a7cd", "#8cbee0",
#   "#f4c7c3", "#e99a91", "#dd6d61", "#d14a3e", "#b73527","#9e1f17"
# )
mycol <- c(
  "#2e5c7b", "#5b8eb2", "#70a7cd", "#8cbee0",   # bleus (inchangés)
  "#f6d2cf",  # rose très clair
  "#f0b2ac",
  "#e89188",
  "#df6e63",
  "#d24c40",
  "#c1362a",
  "#ab231b",
  "#8f150f"   # rouge très foncé
)

# Function to interpolate between given anchor points
# get_col <- function(x, vec_time, mycol) {
#   
#   # Convert hex to RGB
#   rgb_mat <- grDevices::col2rgb(mycol)
#   
#   # Interpolate each channel separately
#   r <- approx(vec_time, rgb_mat[1, ], xout = x, rule = 2)$y
#   g <- approx(vec_time, rgb_mat[2, ], xout = x, rule = 2)$y
#   b <- approx(vec_time, rgb_mat[3, ], xout = x, rule = 2)$y
#   
#   # Convert back to hex
#   grDevices::rgb(r, g, b, maxColorValue = 255)
# }
get_col <- function(x, vec_time, mycol) {
  
  # Convert hex to RGB
  rgb_mat <- grDevices::col2rgb(mycol)
  
  # Prepare output vector
  out <- rep(NA_character_, length(x))
  
  # Indices of non-missing x
  idx <- !is.na(x)
  
  if (any(idx)) {
    # Interpolate each channel only for non-NA values
    r <- approx(vec_time, rgb_mat[1, ], xout = x[idx], rule = 2)$y
    g <- approx(vec_time, rgb_mat[2, ], xout = x[idx], rule = 2)$y
    b <- approx(vec_time, rgb_mat[3, ], xout = x[idx], rule = 2)$y
    
    # Convert back to hex
    out[idx] <- grDevices::rgb(r, g, b, maxColorValue = 255)
  }
  
  out
}

df_simu$col_time_gmwmx = get_col(x = df_simu$mean_time_gmwmx, vec_time = vec_time, mycol = mycol)
df_simu$col_time_mle = get_col(x = df_simu$mean_time_mle, vec_time = vec_time, mycol = mycol)



# format_two_decimals <- function(x) {
#   sprintf("%.2f", round(x, 2))
# }

format_two_decimals <- function(x) {
  out <- rep(NA_character_, length(x))
  idx <- !is.na(x)
  out[idx] <- sprintf("%.2f", round(x[idx], 2))
  out
}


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
#       out[i] <- sprintf("%2d s %2d ds", s_int, ds)
#       
#     } else if (s < 3600) {
#       # Minutes + seconds
#       m <- s %/% 60
#       sec_rem <- round(s %% 60)
#       out[i] <- sprintf("%2d m %2d s", m, sec_rem)
#       
#     } else {
#       # Hours + minutes
#       total_min <- round(s / 60)
#       h <- total_min %/% 60
#       m <- total_min %% 60
#       out[i] <- sprintf("%2d h %2d m", h, m)
#     }
#   }
#   
#   return(out)
# }

format_time <- function(sec) {
  out <- rep(NA_character_, length(sec))
  
  for (i in seq_along(sec)) {
    s <- sec[i]
    
    if (is.na(s)) {
      next  # leave as NA
    }
    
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
  
  out
}

# format time
df_simu$mean_time_gmwmx_formatted =  format_time(df_simu$mean_time_gmwmx)
df_simu$mean_time_mle_formatted =  format_time(df_simu$mean_time_mle)






# start plot --------------------------------------------------
sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))

library(tikzDevice)

tikz(file  = "R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/wn_matern_rw_running_time.tex", width = 10.5, height = 6, standAlone = T)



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
cex_label_legend=1.4
for (i in 1:n) {
  xleft  <- x_offset + (i-1)*(width+spacing)
  xright <- xleft + width
  rect(xleft, 0.5 - height/2, xright, 0.5 + height/2, 
       col=mycol[i], border="black")
  xcenter <- (xleft + xright)/2
  text(x = xcenter, y = 0.5 - height/2 - 0.15, name_vec_time[i], cex=cex_label_legend )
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
  #   text(x = xcenter, y = 0.5 - height/2 - 0.2, "Not \n evaluated", cex=cex_label_legend)
  # }
}
cex_main=2
text(x=.5, y=.8, "Average running time", cex=cex_main)

# first heatmap
# create empty plot
space_top_plot = 1.7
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
    # xi=3
    # yi=9
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_time_gmwmx)
    if(length(col_setting)==0){
      next
    }else{
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      # time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_gmwmx)
      time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_gmwmx_formatted)
      
      # text(x = xi, y = yi, round(time, 2))
      text(x = xi, y = yi, time, col="white", cex=cex_value_text)
      
    }
    

  }
}

line_label = .2
cex_size_label_method = 1.8
mtext(text = "WAMORE", side =3, line = line_label, cex=cex_size_label_method)

# # second heatmap
# # par(mar=c(4.5,5,space_top_plot,1))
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
    # xi=5
    # yi=7
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_time_mle)
    
    if(length(col_setting)==0 || is.na(col_setting)){
      rect(
        xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5,
        density = 15, # Number of lines per inch
        angle = 45,   # Angle of the lines (45 degrees for diagonal)
        border = col_border,
        col = "black" # You can specify a fill color here, or leave it NA for no fill
      )

      next
    }else{
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      # time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_gmwmx)
      time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_mle_formatted)
      
      # text(x = xi, y = yi, round(time, 2))
      
      
      if(sample_size_yi %in% c(7300,  9125, 10950) && any(abs(prop_missing_xi - c(0.35, 0.4)) < 1e-8) ){
        text(x = xi, y = yi, paste0(time, "${\\scalebox{1.6}{*}}$"), col="white", cex=cex_value_text)
      }else if(sample_size_yi %in% c( 9125, 10950) && any(abs(prop_missing_xi - c(0.25, 0.3)) < 1e-8))
        text(x = xi, y = yi, paste0(time, "${\\scalebox{1.6}{*}}$"), col="white", cex=cex_value_text)
      
      
      else{
        text(x = xi, y = yi, time, col="white", cex=cex_value_text)
      }
  
      
      
      
      
    }
    
    # rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    # # time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_mle)
    # 
    # # text(x = xi, y = yi, round(time, 2))
    # time = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_time_mle_formatted)
    # 
    # text(x = xi, y = yi, time, col="white", cex=cex_value_text)
  }
}
mtext(text = "MLE", side =3, line = line_label, cex=cex_size_label_method)




dev.off()



#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/' R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/wn_matern_rw_running_time.tex")






# ------------------------------ heatmpa for type 1 error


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
range(df_simu$type_1_error_mle, na.rm = T)



range(c(df_simu$type_1_error_gmwmx, df_simu$type_1_error_mle), na.rm = T)
.05 - bounds[1]
bounds[2] - .05



bounds[1]
# do graph
step= (bounds[2]-bounds[1])/4
bounds[1] + 24*step
type_1_error_val = seq(bounds[1]-1*step, bounds[1] + 24*step, by=step ) *100
length(type_1_error_val)


# cols <- c("#C8DEFF", "#D6E6FF","white", "#FFD6E0", "#FFC9C9", "#FCA6A6", "#F46D5D", "#D9483A", "#990000")
# mycol <- c( "#b9ceed", "#D6E6FF", "white", "#FFD6E0", "#FFC9C9",
#           "#F08080", "#E85C5C", "#C9302C", "#800000")

mycol = c("#4a90e2", "#E8F0FF", "#F1F6FF", "#FFFFFF", "#FFF0F3", "#FFE4E8",  "#E46363","#EF3B2C", "#CB181D", "#A50F15")
mycol=c("#4a90e2", "#E8F0FF", "#F1F6FF", "#FFFFFF", "#FFF0F3", "#FFE4E8",
        
        "#EFA4B0", "#EA8E9C", "#E67889", "#E16276",
        "#DC4C63", "#D73650", "#D2203D", "#CD0A2A",
        "#C40824", "#BA071F", "#B0061A", "#A60516",
        "#A50F15",
        
        # New 7 reds (darker but not blackish)
        "#9C0E14",
        "#930D13",
        "#8A0C12",
        "#820B11",
        "#790A10",
        "#70090F",
        "#7F0B10")

length(mycol)
length(type_1_error_val)

df_simu$col_type_1_error_gmwmx = get_col(x = df_simu$type_1_error_gmwmx *100, vec_time = type_1_error_val, mycol = mycol)
df_simu$col_type_1_error_mle = get_col(x = df_simu$type_1_error_mle*100, vec_time = type_1_error_val, mycol = mycol)





# start plot --------------------------------------------------

tikz(file  = "R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/wn_matern_rw_type_1_error.tex",
     width = 10.5, height = 6, standAlone = T)

# cex_value_text=1.2
# dev.off()


sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))


mymat = matrix(c(1,1,2,3), nrow=2, byrow=TRUE)
layout(mymat, heights = c(.6, 2))
par(mar=c(0,0,0,0))
plot.new()
width <- .04                          # rectangle width
height <- .25                         # rectangle height
spacing <- 0.015                      # spacing between rectangles



# only show some of the color otherwsie there is too much to show
type_1_error_val_to_show = type_1_error_val[c(1:6, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25)]
mycol_to_show = mycol[c(1:6, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25)]

# plot these value and color 
n = length(mycol_to_show)+1
total_width <- n*width + (n-1)*spacing

first_rect = 2
last_rec = 6
x_offset <- 0.5 - total_width/2
x_start_grey_rectangle = x_offset + ((first_rect-1)*width + (first_rect-2)*spacing)+spacing/2
x_end_grey_rectangle = x_offset + ((last_rec)*width + (last_rec-1)*spacing) + spacing/2

# first_pos_left <- x_offset + width + spacing
# first4_right <- x_offset + (5*width + 4*spacing)

# draw grey background rectangle (slightly taller so border is visible)
rect(x_start_grey_rectangle, 0.5 - height/2 - 0.02,
     x_end_grey_rectangle, 0.5 + height/2 + 0.02,
     col = "grey60", border = NA)

# # Offset to center horizontally
# x_offset <- 0.5 - total_width/2
# first4_left  <- x_offset+width + spacing
# first4_right <- x_offset + (6*width + 5*spacing)
# 
# # draw grey background rectangle (slightly taller so border is visible)
# rect(first4_left - 0.005, 0.5 - height/2 - 0.02,
#      first4_right + 0.005, 0.5 + height/2 + 0.02,
#      col = "grey60", border = NA)

# Draw rectangles centered
# cex_value_legend = 1.3
for (i in 1:n) {

  
  if(i==n){
    xleft  <- x_offset + (i-1)*(width+spacing)
    xright <- xleft + width
    rect(
      xleft = xleft,
      ybottom = 0.5 - height/2,
      xright = xright,
      ytop = 0.5 + height/2,
      density = 15, # Number of lines per inch
      angle = 45,   # Angle of the lines (45 degrees for diagonal)
      border = "black",
      col = "black" # You can specify a fill color here, or leave it NA for no fill
    )
    xcenter <- (xleft + xright)/2
    text(x = xcenter, y = 0.5 - height/2 - 0.2, "Not \n evaluated", cex=cex_label_legend)
  }else{
    # i=3
    xleft  <- x_offset + (i-1)*(width+spacing)
    xright <- xleft + width
    rect(xleft, 0.5 - height/2, xright, 0.5 + height/2,
         col=mycol_to_show[i], border="black")
    xcenter <- (xleft + xright)/2
    
    text(x = xcenter, y = 0.5 - height/2 - 0.15, paste0(format_two_decimals(type_1_error_val_to_show[i]), "\\%"), cex=cex_label_legend)
    
    
  }
  
  
}




# n=length(mycol)+1
# # Total width of all rectangles + spacings
# total_width <- n*width + (n-1)*spacing
# 
# # Offset to center horizontally
# x_offset <- 0.5 - total_width/2
# first4_left  <- x_offset+width + spacing
# first4_right <- x_offset + (6*width + 5*spacing)
# 
# # draw grey background rectangle (slightly taller so border is visible)
# rect(first4_left - 0.005, 0.5 - height/2 - 0.02,
#      first4_right + 0.005, 0.5 + height/2 + 0.02,
#      col = "grey60", border = NA)
# 
# # Draw rectangles centered
# # cex_value_legend = 1.3
# for (i in 1:n) {
#   # i=3
#   xleft  <- x_offset + (i-1)*(width+spacing)
#   xright <- xleft + width
#   rect(xleft, 0.5 - height/2, xright, 0.5 + height/2,
#        col=mycol[i], border="black")
#   xcenter <- (xleft + xright)/2
#   if((i%%2 ==0 && i > 6) || (i<=6)){
#     text(x = xcenter, y = 0.5 - height/2 - 0.15, paste0(format_two_decimals(type_1_error_val[i]), "\\%"), cex=cex_label_legend)
#     
#   }
# 
#   if(i==n){
#     xleft  <- x_offset + (i-1)*(width+spacing)
#     xright <- xleft + width
#     rect(
#       xleft = xleft,
#       ybottom = 0.5 - height/2,
#       xright = xright,
#       ytop = 0.5 + height/2,
#       density = 15, # Number of lines per inch
#       angle = 45,   # Angle of the lines (45 degrees for diagonal)
#       border = "black",
#       col = "black" # You can specify a fill color here, or leave it NA for no fill
#     )
#     xcenter <- (xleft + xright)/2
#     text(x = xcenter, y = 0.5 - height/2 - 0.2, "Not \n evaluated", cex=cex_label_legend)
#   }
#   
#   
#   }
# cex_main=1.8
text(x=.5, y=.9, "Type I error", cex=cex_main)
cex_annotation = 1
text(x=.223, y=.72, "95\\% Simulation error tolerance", cex=cex_annotation, col="grey40")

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
    
    if(length(col_setting)==0 || is.na(col_setting)){
      rect(
        xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5,
        density = 15, # Number of lines per inch
        angle = 45,   # Angle of the lines (45 degrees for diagonal)
        border = col_border,
        col = "black" # You can specify a fill color here, or leave it NA for no fill
      )
    }else{
      
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      type_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_gmwmx)
      text(x = xi, y = yi,format_two_decimals(type_error*100) , col="black", cex  = cex_value_text)
    }
  }
}

# line_label = .2
# cex_size_label_method = 1.5
mtext(text = "WAMORE", side =3, line = line_label, cex=cex_size_label_method)

# mtext(text = "GMWMX", side =3, line = line_label, cex=cex_size_label_method)

# second heatmap
# par(mar=c(4.5,3.5,vert_dist,2))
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
    
    if(sample_size_yi %in% c(7300,  9125, 10950) && any(abs(prop_missing_xi - c(0.35, 0.4)) < 1e-8) ){
      rect(
        xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5,
        density = 15, # Number of lines per inch
        angle = 45,   # Angle of the lines (45 degrees for diagonal)
        border = col_border,
        col = "black" # You can specify a fill color here, or leave it NA for no fill
      )
    }else if(sample_size_yi %in% c( 9125, 10950) && any(abs(prop_missing_xi - c(0.25, 0.3)) < 1e-8)){
      rect(
        xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5,
        density = 15, # Number of lines per inch
        angle = 45,   # Angle of the lines (45 degrees for diagonal)
        border = col_border,
        col = "black" # You can specify a fill color here, or leave it NA for no fill
      )
    # }
    #   text(x = xi, y = yi, paste0(time, "${\\scalebox{1.6}{*}}$"), col="white", cex=cex_value_text)
    # 
    # 
    # 
    # if(length(col_setting)==0 || is.na(col_setting)){
    #   rect(
    #     xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5,
    #     density = 15, # Number of lines per inch
    #     angle = 45,   # Angle of the lines (45 degrees for diagonal)
    #     border = col_border,
    #     col = "black" # You can specify a fill color here, or leave it NA for no fill
    #   )
    }else{
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
      type_1_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_mle)
      
      text(x = xi, y = yi, format_two_decimals(type_1_error*100), col="black", cex  = cex_value_text)
    }
  }
}
mtext(text = "MLE", side =3, line = line_label,cex=cex_size_label_method)





dev.off()



#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/' R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/wn_matern_rw_type_1_error.tex")




# # ----------------------------------------------------------------------   plot for the ratio of CI
# 
# 
# 
# # ------------------------------------------ One heatmap for the ratio of length of confidence intervals
tikz(file  = "R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/wn_matern_rw_ratio_length_ci.tex", width = 6, height = 6, standAlone = T)

# 

sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365

range_ratio_over_all_settings = range(df_simu$median_ratio_length_ci_gmwmx_over_mle, na.omit=T)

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
    # xi=3
    # yi=9
    sample_size_yi  = sample_size[xi]
    prop_missing_xi = proportion_missingness[yi]
    # col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_type_1_error_gmwmx)
    ratio = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(median_ratio_length_ci_gmwmx_over_mle)
    

      
      if(sample_size_yi %in% c(7300,  9125, 10950) && any(abs(prop_missing_xi - c(0.35, 0.4)) < 1e-8) ){
        rect(
          xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5,
          density = 15, # Number of lines per inch
          angle = 45,   # Angle of the lines (45 degrees for diagonal)
          border = col_border,
          col = "black" # You can specify a fill color here, or leave it NA for no fill
        )
      }else if(sample_size_yi %in% c( 9125, 10950) && any(abs(prop_missing_xi - c(0.25, 0.3)) < 1e-8)){
        # rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col="white", border = col_border)
        # text(x = xi, y = yi,round(ratio, digits = 3), col="black", cex  = cex_value_text)
        rect(
          xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5,
          density = 15, # Number of lines per inch
          angle = 45,   # Angle of the lines (45 degrees for diagonal)
          border = col_border,
          col = "black" # You can specify a fill color here, or leave it NA for no fill
        )
 
    }else{
      rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col="white", border = col_border)
      text(x = xi, y = yi,round(ratio, digits = 2), col="black", cex  = cex_value_text)
      
    }
    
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
system("pdflatex -output-directory='R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/' R/new_simu_wn_matern_rw_w_missing/img/new_img_nov_dec_25/wn_matern_rw_ratio_length_ci.tex")

