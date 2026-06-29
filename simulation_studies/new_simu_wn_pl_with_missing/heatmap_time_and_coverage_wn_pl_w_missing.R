rm(list=ls())


library(dplyr)
load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_3650.rda")
df_3650 = df_all_results
load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_5475.rda")
df_5475 = df_all_results
load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_7300.rda")
df_7300 = df_all_results
load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_9125.rda")
df_9125 = df_all_results
load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_10950.rda")
df_10950 = df_all_results
df_all_results = dplyr::bind_rows(df_3650, df_5475, df_7300, df_9125, df_10950) %>% filter(pstar>=.6)


df_all_results = df_all_results %>% arrange(-missing_mechanism, id_slurm)
sum(is.na(df_all_results$sigma_2_pl_gmwmx))
sum(is.na(df_all_results$sigma_2_pl_mle))

# count results
df_count <- df_all_results %>%
  group_by(missing_mechanism, n) %>%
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
    mean_time_mle = mean(time_hector, na.rm = TRUE),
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

# 1sec 10 sec 30 sec 1mn 5min 10min 30min 1h 2h
vec_time = c(1, 5, 30, 60, 5*60, 10 * 60, 30*60, 60^2,2*60^2 )
name_vec_time = c("1 s", "5 s","30 s", "1 m", "5 m", "10 m", "30 m", "1 h", "2 h")

mycol=c(
  "#2e5c7b", "#5b8eb2", "#70a7cd", "#8cbee0",
  "#f4c7c3", "#e99a91", "#dd6d61", "#d14a3e", "#b73527"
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
# format time
# format_time <- function(sec) {
#   out <- character(length(sec))
#   
#   for (i in seq_along(sec)) {
#     s <- round(sec[i])
#     
#     if (s < 60) {
#       # Less than 1 min → show seconds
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
#       # Less than 1 hour → show minutes + seconds
#       m <- s %/% 60
#       sec_rem <- s %% 60
#       if (sec_rem == 0) {
#         out[i] <- sprintf("%d m", m)
#       } else {
#         out[i] <- sprintf("%d m %d s", m, sec_rem)
#       }
#       
#     } else {
#       # 1 hour or more → round to nearest minute
#       total_min <- round(s / 60)      # total minutes rounded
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
  
  for (i in seq_along(sec)) {
    s <- sec[i]
    
    if (s < 60) {
      # Seconds + deciseconds
      s_int <- floor(s)
      ds <- round((s - s_int) * 10)  # deciseconds
      out[i] <- sprintf("%2d s %2d ds", s_int, ds)
      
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

# format time
df_simu$mean_time_mle_formatted =  format_time(df_simu$mean_time_mle)
df_simu$mean_time_gmwmx_formatted =  format_time(df_simu$mean_time_gmwmx)






# start plot --------------------------------------------------
sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))

library(tikzDevice)

tikz(file  = "R/new_simu_wn_pl_with_missing/img/wn_pl_running_time.tex", width = 9, height = 6, standAlone = T)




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
mtext(side=2, text = "Proportion of missing \\%", line=3.5, cex=cex_lab)


cex_value_text= 1.2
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
mtext(text = "GMWMX", side =3, line = line_label, cex=cex_size_label_method)

# second heatmap
# par(mar=c(4.5,5,space_top_plot,1))
plot(1, type = "n", xlab = "", ylab = "", las=1,
     xaxt="n", yaxt="n",bty="n",
     xlim = c(0.5, length(sample_size)+.5), 
     ylim = c(0.5, length(proportion_missingness)+.5))
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis, line=line_x_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness*100, las=1, cex.axis=cex_axis,  line=line_y_axis)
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



#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_pl_with_missing/img/' R/new_simu_wn_pl_with_missing/img/wn_pl_running_time.tex")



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

qnorm(.995)

# prendre le truc asymptotique * 2 ou *1.95



# nominal_alpha=.05
# nsim=500
# nominal_alpha + c(-1,1)* qnorm(1-beta/2) * sqrt((nominal_alpha * (1 - nominal_alpha)) / nsim)
df_simu$type_1_error_gmwmx = 1-df_simu$mean_trend_inside_ci_gmwmx
df_simu$type_1_error_mle = 1-df_simu$mean_trend_inside_ci_mle
range(df_simu$type_1_error_gmwmx, df_simu$type_1_error_mle)
# check if any outside of bounds
dplyr::between(df_simu$type_1_error_gmwmx, left = bounds[1], right = bounds[2])
dplyr::between(df_simu$type_1_error_mle, left = bounds[1], right = bounds[2])

# do graph
step= (bounds[2]-bounds[1])/4
seq(bounds[1],.09, by=step ) *100
type_1_error_val = c(3.20, 4.15, 5.10, 6.05, 7.00, 7.95, 8.90)
# mycol = c("#6ea7cd","#85c1e9","#fadbd8","#ee9d95","#f1948a","#d0655e","#8b0000")
# mycol = c(
#   "#6ea7cd",  # bluish
#   "#85c1e9",  # light blue
#   "#fde0dd",  # very light pinkish white
#   "#fcae91",  # soft salmon
#   "#fb6a4a",  # bright red-orange
#   "#e34a33",  # medium-strong red (less harsh than #de2d26)
#   "#b30000"   # deep but softer red (less dark than #a50f15)
# )
# mycol <- c(
#   "#6ea7cd",  # bluish
#   "#85c1e9",  # light blue
#   "#fde0dd",  # very light pinkish white
#   "#fdd5c1",  # lighter salmon (closer to white than #fcae91)
#   "#fcae91",  # soft salmon (kept as midpoint, lighter than before)
#   "#f46d5d",  # softer medium red (less harsh than #e34a33)
#   "#cc2929"   # softened deep red (less dark than #b30000)
# )

mycol= c( "#6ea7cd",  # bluish
          "#85c1e9",  # light blue
          "#fde0dd",  # very light pinkish white
          "#fdd5c1",  # lighter peach (less red)
          "#fcbba1",  # soft peach (less red than #fcae91)
          "#fb8c6e",  # warm coral (softer than #f46d5d)
          "#f46d5d")  # soft muted coral/orange (less red than #f46d5d))



df_simu$col_type_1_error_gmwmx = get_col(x = df_simu$type_1_error_gmwmx *100, vec_time = type_1_error_val, mycol = mycol)
df_simu$col_type_1_error_mle = get_col(x = df_simu$type_1_error_mle*100, vec_time = type_1_error_val, mycol = mycol)





# start plot --------------------------------------------------

tikz(file  = "R/new_simu_wn_pl_with_missing/img/wn_pl_type_1_error.tex", width = 9, height = 6, standAlone = T)

# cex_value_text=1.2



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
first4_left  <- x_offset
first4_right <- x_offset + (5*width + 4*spacing)

# draw grey background rectangle (slightly taller so border is visible)
rect(first4_left - 0.005, 0.5 - height/2 - 0.02,
     first4_right + 0.005, 0.5 + height/2 + 0.02,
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
text(x=.5, y=.9, "Type 1 error", cex=cex_main)
cex_annotation = 1
text(x=.43, y=.72, "95\\% Simulation error tolerance", cex=cex_annotation, col="grey40")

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
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    type_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_gmwmx)
    text(x = xi, y = yi,format_two_decimals(type_error*100) , col="white", cex  = cex_value_text)
  }
}

# line_label = .2
# cex_size_label_method = 1.5
mtext(text = "GMWMX", side =3, line = line_label, cex=cex_size_label_method)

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
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    type_1_error = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(type_1_error_mle)
    
    text(x = xi, y = yi, format_two_decimals(type_1_error*100), col="white", cex  = cex_value_text)
  }
}
mtext(text = "MLE", side =3, line = line_label,cex=cex_size_label_method)





dev.off()



#  compile in pdf
system("pdflatex -output-directory='R/new_simu_wn_pl_with_missing/img/' R/new_simu_wn_pl_with_missing/img/wn_pl_type_1_error.tex")



#--------------------------------------------- heatmap of ratio of length of CI

range(df_simu$mean_ratio_length_ci_gmwmx_over_mle)
seq(1, 2.8, length.out=7)


# 1sec 10 sec 30 sec 1mn 5min 10min 30min 1h 2h
vec_ratio = c(1, 1.3, 1.6, 1.9, 2.2, 2.5, 2.8)

mycol = c("#D6EAF8", "#7DB8DF", "#82B6D9", "#70A7CD", "#4C7D9F", "#2C5C7B", 
          "#154360")
df_simu$col_ratio_length_ci = get_col_for_time(x = df_simu$mean_ratio_length_ci_gmwmx_over_mle, vec_time = vec_ratio, mycol = mycol)

# start plot --------------------------------------------------
sample_size = sort(unique(df_simu$n))
sample_size_in_year = sample_size/365
proportion_missingness = rev(1- sort(unique(df_simu$missing_mechanism)))

mymat = matrix(c(1,2), nrow=2, byrow=TRUE)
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
for (i in 1:n) {
  xleft  <- x_offset + (i-1)*(width+spacing)
  xright <- xleft + width
  rect(xleft, 0.5 - height/2, xright, 0.5 + height/2, 
       col=mycol[i], border=NA)
  xcenter <- (xleft + xright)/2
  text(x = xcenter, y = 0.5 - height/2 - 0.09, vec_ratio[i])
}
# cex_main=1.3
text(x=.5, y=.8, "Average ratio of CI length (GMWMX over MLE)", cex=cex_main)

# first heatmap
# create empty plot
par(mar=c(4.5,5,.5,2))
plot(1, type = "n", xlab = "", ylab = "", las=1,xaxt="n",yaxt="n", bty="n",
     # xaxt="n", yaxt="n",
     xlim = c(0.5, length(sample_size)+.5), 
     ylim = c(0.5, length(proportion_missingness)+.5))
cex_axis=1.3
axis(1, at=seq(length(sample_size_in_year)), labels = sample_size_in_year, cex.axis=cex_axis)
axis(2, at=seq(length(proportion_missingness)), labels = proportion_missingness, las=1, cex.axis=cex_axis)
cex_lab=1.4
mtext(side=1, text = "Sample size (Years)", line=3, cex=cex_lab)
mtext(side=2, text = "Proportion of missing", line=3.5, cex=cex_lab)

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
    col_setting = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(col_ratio_length_ci)
    rect(xleft = xi-.5, xright = xi+.5, ybottom = yi-.5,ytop = yi+.5 , col=col_setting, border = col_border)
    ratio = df_simu%>% filter(missing_mechanism == (1-prop_missing_xi)) %>% filter(n == sample_size_yi) %>% pull(mean_ratio_length_ci_gmwmx_over_mle)
    text(x = xi, y = yi, round(ratio, 2), col="black")
  }
}


