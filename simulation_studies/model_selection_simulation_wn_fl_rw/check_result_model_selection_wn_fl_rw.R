# clean env
rm(list=ls())


# library
library(dplyr)


# load 40 years
load("R/model_selection_simulation_wn_fl_rw/results/40_years/mat_result_simulation_2024-10-31_10-24-56.rda")
df_all_result_first_500 = df_all_results
# load the other realizations that wre performed on yggdrasil
load("R/model_selection_simulation_wn_fl_rw/results/40_years/mat_result_simulation_2024-11-01_17-17-28.rda")
# reorder and make sure
df_all_results = df_all_results %>% arrange(sigma_2_rw, id_slurm)
unique(df_all_results$id_slurm) %>% sort()





# merge with results on baobab cluster
df_all_results_40 = dplyr::bind_rows(df_all_result_first_500, df_all_results)

df_all_results_40 = df_all_results_40 %>%
  arrange(sigma_2_rw, id_slurm) %>%
  mutate(time_mle = time_hector_wn_fl+time_hector_wn_fl_rw)

rm(df_all_result_first_500)
rm(df_all_results)

# df_count = df_all_results %>%
#   group_by(sigma_2_rw) %>%
#   summarise(n=n())
# df_count


# load 20 years
load("R/model_selection_simulation_wn_fl_rw/results/20_years/mat_result_simulation_2024-10-25_19-28-36.rda")

# 
# # colnames
# colnames(df_all_results)
# sort(unique(df_all_results$id_slurm))
# sort(unique(df_all_results$sigma_2_rw))
# 
# sort(unique(df_all_results$n)) / 365


# count results

# df_all_results = df_all_results %>% group_by(sigma_2_rw)%>% slice_head(n=1000)


# structure
df_all_results_20 = df_all_results %>%
  arrange(sigma_2_rw, id_slurm) %>%
  mutate(time_mle = time_hector_wn_fl+time_hector_wn_fl_rw)
rm(df_all_results)


# df_time= df_all_results %>% dplyr::select(sigma_2_rw, id_slurm, time_mle, time_gmwmx)%>% 
#   group_by(sigma_2_rw) %>%
#   summarise(mean_time_gmwmx = mean(time_gmwmx),
#             mean_time_mle = mean(time_mle))
# 
# df_time
# 
# # aggregate
# colnames(df_all_results)



df_selection_20 = df_all_results_20 %>%
  group_by(sigma_2_rw) %>% 
  summarise(
            emp_selection_wn_fl_rw_gmwmx_criteron = mean(c_hat_wn_fl_rw<c_hat_wn_fl),
            emp_selection_wn_fl_rw_aic = mean(AIC_mle_wn_fl_rw<AIC_mle_wn_fl),
            emp_selection_wn_fl_rw_bic = mean(BIC_mle_wn_fl_rw<BIC_mle_wn_fl),
  )

df_selection_40 = df_all_results_40 %>%
  group_by(sigma_2_rw) %>% 
  summarise(
    emp_selection_wn_fl_rw_gmwmx_criteron = mean(c_hat_wn_fl_rw<c_hat_wn_fl),
    emp_selection_wn_fl_rw_aic = mean(AIC_mle_wn_fl_rw<AIC_mle_wn_fl),
    emp_selection_wn_fl_rw_bic = mean(BIC_mle_wn_fl_rw<BIC_mle_wn_fl),
    n=n()
  )






# ----------------------- plot for model selection simulation



library(tikzDevice)
tikz(file  = "R/model_selection_simulation_wn_fl_rw/plot/plot_simu_model_selection.tex",
     width = 8, height = 5, standAlone = T)
# dev.off()
# plot
par(xpd=F)
mat=matrix(c(1,1,2,3), ncol=2, nrow =2 , byrow = T)
mat
layout(mat = mat, heights =c( .12, 1), widths = c(1.15,1))

par(mar = c(0, 0, 0, 0))
plot.new()
lwd_line = 2
legend("center",
       horiz =T, legend = c("AIC", "WAMORE Criterion"),
      lwd = lwd_line,
       col = c("darkblue", "darkorange"),
       lty=c(1,1),
       bty = "n",
      cex=2
       # cex=cex_legend_val,
       # pt.cex=c(1,1,3),
       # pch=c(16,16, 15)
)
par(mar= c(5,7,2,1))
plot(x = df_selection_20$sigma_2_rw, y = df_selection_20$emp_selection_wn_fl_rw_aic, 
     type="l", xlab="", ylab="", col="darkblue", las=1, ylim=c(0,1), cex.axis=1.5)
grid(col="grey90", lty=1)
lwd_line = 2
lines(x = df_selection_20$sigma_2_rw, y = df_selection_20$emp_selection_wn_fl_rw_aic,
      col="darkblue", lwd=lwd_line)
cex_pt.points = .4
# points(x = df_selection$sigma_2_rw, y = df_selection$emp_selection_wn_fl_rw_aic,
#        col="darkblue", pch=16, pt.cex=cex_pt.points)
lines(x = df_selection_20$sigma_2_rw, y = df_selection_20$emp_selection_wn_fl_rw_gmwmx_criteron, 
      col="darkorange",  lwd=lwd_line)


# points(x = df_selection$sigma_2_rw, y = df_selection$emp_selection_wn_fl_rw_gmwmx_criteron, 
#        col="darkorange",pch=16, pt.cex=cex_pt.points)
par(xpd=T)

cex_axis_label_size = 1.5
mtext(side = 1, text = "$\\sigma^2_{\\mathrm{RW}}$", line = 3, cex=cex_axis_label_size)
val_up = 1
mtext(side=3, text = "20 years", line = val_up, cex=1.7)
par(xpd=F)
mtext(side = 2, text = "Empirical probability of \n selecting model WN + FL + RW", line = 3.5, cex = cex_axis_label_size)
# abline(h=1, lwd=1.5)
box()


par(mar= c(5,3,2,1))
plot(x = df_selection_40$sigma_2_rw, y = df_selection_40$emp_selection_wn_fl_rw_aic, 
     type="l", xlab="", ylab="", col="darkblue", las=1, ylim=c(0,1), cex.axis=1.5)
mtext(side = 1, text = "$\\sigma^2_{\\mathrm{RW}}$", line = 3, cex=cex_axis_label_size)
grid(col="grey90", lty=1)
lines(x = df_selection_40$sigma_2_rw, y = df_selection_40$emp_selection_wn_fl_rw_aic,
      col="darkblue", lwd=lwd_line)
cex_pt.points = .4
# points(x = df_selection$sigma_2_rw, y = df_selection$emp_selection_wn_fl_rw_aic,
#        col="darkblue", pch=16, pt.cex=cex_pt.points)
lines(x = df_selection_40$sigma_2_rw, y = df_selection_40$emp_selection_wn_fl_rw_gmwmx_criteron, 
      col="darkorange",  lwd=lwd_line)


# points(x = df_selection$sigma_2_rw, y = df_selection$emp_selection_wn_fl_rw_gmwmx_criteron, 
#        col="darkorange",pch=16, pt.cex=cex_pt.points)
# mtext(side = 1, text = "$\\sigma^2\\_{\\mathrm{RW}}$", line = 3)
# mtext(side = 2, text = "Empirical probability of selecting model WN+FL+RW", line = 3)
# abline(h=1, lwd=1.5)
mtext(side=3, text = "40 years", line = val_up, cex =1.7)
box()


dev.off()
# 
# #  compile in pdf
system("pdflatex -output-directory='R/model_selection_simulation_wn_fl_rw/plot'  R/model_selection_simulation_wn_fl_rw/plot/plot_simu_model_selection.tex")










# ------------------------------------------------- graph with different ways to compute variance of the wavelet variance




# load data with different ways to compute variance of wavelet variance and compute criterion
load("R/model_selection_simulation_wn_fl_rw/results/20_years_different_way_to_compute_var_wv/mat_result_simulation_2025-03-14_02-10-39.rda")


df_all_results_different_var_wvar = df_all_results
rm(df_all_results)

df_selection_20_different_var_wvar = df_all_results_different_var_wvar %>%
  group_by(sigma_2_rw) %>% 
  summarise(
    emp_selection_wn_fl_rw_gmwmx_criteron_whole_mat_j1 = mean(c_hat_wn_fl_rw_whole_mat_J_1_smaller_than_c_hat_wn_fl_whole_mat_J_1),
    emp_selection_wn_fl_rw_gmwmx_criteron_whole_mat_j2 = mean(c_hat_wn_fl_rw_whole_mat_J_2_smaller_than_c_hat_wn_fl_whole_mat_J_2),
    emp_selection_wn_fl_rw_gmwmx_criteron_stationary_approx_j1 = mean(c_hat_wn_fl_rw_stationary_approx_J_1_smaller_than_c_hat_wn_fl_stationary_approx_J_1),
    emp_selection_wn_fl_rw_gmwmx_criteron_stationary_approx_j2 = mean(c_hat_wn_fl_rw_stationary_approx_J_2_smaller_than_c_hat_wn_fl_stationary_approx_J_2),
    
    )


# do plot
# plot
par(xpd=F)
mat=matrix(c(1,2), ncol=1, nrow =2 , byrow = T)
mat
layout(mat = mat, heights =c( .12, 1))

par(mar = c(0, 0, 0, 0))
plot.new()
lwd_line = 1.7
legend("center",
       ncol=2,
       legend = c("Full matrix J1", "Full matrix J2", 
                  "Stationary approx J1", "Stationary approx J2", "AIC"),
       lwd = lwd_line,
       col = c(rep("#7465d1",2 ), rep( "#f2a0b9", 2), "#7AC7A3"),
       lty=c(1,1,1,1,1),
       pch=c(15, 17, 15,17, 16),
       bty = "n"
)
par(mar= c(5,5,2,1))
plot(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_whole_mat_j1, 
     type="l", xlab="", ylab="", col="#7465d1", las=1, ylim=c(0,1))
grid(col="grey90", lty=1)

# full matrix j2 scales
lines(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_whole_mat_j1,
      col="#7465d1")
points(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_whole_mat_j1,
             col="#7465d1", pch=15)


# full matrix j2 scales
lines(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_whole_mat_j2,
      col="#7465d1")
points(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_whole_mat_j2,
       col="#7465d1", pch=17)

# stationary j1 scales
lines(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_stationary_approx_j1,
      col="#f2a0b9")
points(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_stationary_approx_j1,
       col="#f2a0b9", pch=15)

# j2
lines(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_stationary_approx_j2,
      col="#f2a0b9")
points(x = df_selection_20_different_var_wvar$sigma_2_rw, y = df_selection_20_different_var_wvar$emp_selection_wn_fl_rw_gmwmx_criteron_stationary_approx_j2,
       col="#f2a0b9", pch=17)



# mle
points(x = df_selection_20$sigma_2_rw, y = df_selection_20$emp_selection_wn_fl_rw_aic,
       col="#7AC7A3", pch=16)
lines(x = df_selection_20$sigma_2_rw, y = df_selection_20$emp_selection_wn_fl_rw_aic,
      col="#7AC7A3")
# lines(x = df_selection_20$sigma_2_rw, y = df_selection_20$emp_selection_wn_fl_rw_gmwmx_criteron, 
#       col="darkorange",  lwd=lwd_line)


# points(x = df_selection$sigma_2_rw, y = df_selection$emp_selection_wn_fl_rw_gmwmx_criteron, 
#        col="darkorange",pch=16, pt.cex=cex_pt.points)
par(xpd=T)
cex_size=1.3
mtext(side = 1, text = "$\\sigma^2_{\\mathrm{RW}}$", line = 3, cex=cex_size)
val_up = 1
mtext(side=3, text = "20 years", line = val_up)
par(xpd=F)
mtext(side = 2, text = "Empirical probability of selecting model WN+FL+RW", line = 3)
# abline(h=1, lwd=1.5)
box()



#------------------------------------------------------------------



# check df selection
df_selection_20$emp_selection_wn_fl_rw_gmwmx_criteron[1]
df_selection_20$emp_selection_wn_fl_rw_aic[1]

df_selection_40$emp_selection_wn_fl_rw_gmwmx_criteron[1]
df_selection_40$emp_selection_wn_fl_rw_aic[1]

summary(df_selection_20$emp_selection_wn_fl_rw_gmwmx_criteron- 
        df_selection_20$emp_selection_wn_fl_rw_aic)

summary(df_selection_40$emp_selection_wn_fl_rw_gmwmx_criteron- 
          df_selection_40$emp_selection_wn_fl_rw_aic)

summary(df_all_results_20$time_gmwmx)
79%%60

summary(df_all_results_20$time_mle)
244 /60
244 %% 60

summary(df_all_results_40$time_gmwmx)
246 / 60
246 %% 60
summary(df_all_results_40$time_mle)
1748 / 60
1748%%60
