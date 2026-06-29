rm(list=ls())
load("~/github_repo/gmwmx_model_selection/R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/results/df_result_simu_wn_matern_rw_w_missing_w_mdl_selection__2025-02-27_18-57-22.22196.rda")

df_all_results_init_size = df_all_results

rm(df_all_results)

# load 5 years more
load("~/github_repo/gmwmx_model_selection/R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/results/df_result_simu_wn_matern_rw_w_missing_w_mdl_selection__2025-03-05_09-28-03.468805_5_years_more.rda")
df_all_results_5_years_more = df_all_results
rm(df_all_results)
unique(df_all_results_5_years_more$n)


# load 10 years more
load("~/github_repo/gmwmx_model_selection/R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/results/df_result_simu_wn_matern_rw_w_missing_w_mdl_selection__2025-03-05_18-53-52.955824_10_years_more.rda")
df_all_results_10_years_more = df_all_results
rm(df_all_results)
unique(df_all_results_10_years_more$n)



# load 15 years more
load("~/github_repo/gmwmx_model_selection/R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/results/df_result_simu_wn_matern_rw_w_missing_w_mdl_selection__2025-03-12_15-59-47.96073_15_years_more.rda")
df_all_results_15_years_more = df_all_results
rm(df_all_results)










# check coverage
mean(df_all_results_init_size$trend_inside_ci_gmwmx)
mean(df_all_results_init_size$trend_inside_ci_mle)

mean(df_all_results_5_years_more$trend_inside_ci_gmwmx)
mean(df_all_results_5_years_more$trend_inside_ci_mle)

mean(df_all_results_10_years_more$trend_inside_ci_gmwmx)
mean(df_all_results_10_years_more$trend_inside_ci_mle)

mean(df_all_results_15_years_more$trend_inside_ci_gmwmx)
mean(df_all_results_15_years_more$trend_inside_ci_mle)

#--------------------------------------- do plot of coverage at selected model


coverage_at_selected_model_aic = c(mean(df_all_results_init_size$trend_inside_ci_mle),
                                   mean(df_all_results_5_years_more$trend_inside_ci_mle),
                                   mean(df_all_results_10_years_more$trend_inside_ci_mle),
                                   mean(df_all_results_15_years_more$trend_inside_ci_mle))



coverage_at_selected_model_gmwmx = c(mean(df_all_results_init_size$trend_inside_ci_gmwmx),
                                     mean(df_all_results_5_years_more$trend_inside_ci_gmwmx),
                                     mean(df_all_results_10_years_more$trend_inside_ci_gmwmx),
                                     mean(df_all_results_15_years_more$trend_inside_ci_gmwmx)
)




library(tikzDevice)




tikz(file="R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/emp_coverage_wn_matern_rw_w_missing_w_mdl_selection.tex",
     width=5,height=5, standAlone = T)
pt_cex_size=1.2
m <- matrix(c(1,2),  nrow = 2, ncol = 1, byrow = TRUE)
layout(mat = m, heights = c(.1,1))
col= c("orange", "blue4")
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center",
       horiz = T, legend = c("GMWMX", "AIC"),pch=16,
       pt.cex=pt_cex_size,
       col =col,
       lty=1,
       bty = "n"
)
nominal_coverage <- .95

par(mar=c(3,4,1,1))
plot(NA,
     xlim = c(1, 4), cex.lab = 1.3,
     ylim = c(.6, 1),
     las = 2, ylab = "", xaxt = "n", xlab = NA, yaxt = "n"
)
mtext(side = 2, "Empirical coverage \\%",  line = 2.5)
nsim <- 1000
limits_error_sim <- nominal_coverage + c(1, -1) * 2 * sqrt((nominal_coverage * (1 - nominal_coverage)) / nsim)
rect(-4,
     ybottom = limits_error_sim[1], xleft = 16, ytop = limits_error_sim[2],
     col = "#d8d8d8", border = NA
)
for (i in 1:15) {
  abline(v = i, col = "grey80")
}
y_ticks <- seq(from = .6, to = 1, by = .05)
for (i in y_ticks) {
  abline(h = i, col = "grey80")
}

abline(h = nominal_coverage)
box()
# abline(v = c(5.5, 10.5), col = "black")

start_date <- 52342
end_date_signal <- 59030
(end_date_signal-start_date  ) /364.25

axis(2, at = y_ticks, labels = y_ticks * 100, las = 1)
axis(1, at = 1:4, labels = c("18.36", "23.36 ", "28.36 ", "33.36"), las = 1)


points(1:4, y = coverage_at_selected_model_gmwmx, col = col[1], pch=16,cex=pt_cex_size)
lines(1:4, y = coverage_at_selected_model_gmwmx, col = col[1])
points(1:4, y = coverage_at_selected_model_aic, col = col[2], pch=16,cex=pt_cex_size)
lines(1:4, y = coverage_at_selected_model_aic, col = col[2])


dev.off()


#  compile in pdf
system("pdflatex -output-directory='R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/' R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/emp_coverage_wn_matern_rw_w_missing_w_mdl_selection.tex")




# -------------------------------------- do plot of selection rate









# check proportion of correctly selected model
mean(df_all_results_init_size$selected_model_gmwmx == 2)
mean(df_all_results_init_size$selected_model_aic == 2)


mean(df_all_results_5_years_more$selected_model_gmwmx == 2)
mean(df_all_results_5_years_more$selected_model_aic == 2)

mean(df_all_results_10_years_more$selected_model_gmwmx == 2)
mean(df_all_results_10_years_more$selected_model_aic == 2)

mean(df_all_results_15_years_more$selected_model_gmwmx == 2)
mean(df_all_results_15_years_more$selected_model_aic == 2)






# ------------------------------- plot selection rate
correct_selection_rate_gmwmx = c(mean(df_all_results_init_size$selected_model_gmwmx == 2),
                                 mean(df_all_results_5_years_more$selected_model_gmwmx == 2),
                                 mean(df_all_results_10_years_more$selected_model_gmwmx == 2),
                                 mean(df_all_results_15_years_more$selected_model_gmwmx == 2))

correct_selection_rate_aic = c(mean(df_all_results_init_size$selected_model_aic == 2),
                               mean(df_all_results_5_years_more$selected_model_aic == 2),
                               mean(df_all_results_10_years_more$selected_model_aic == 2),
                               mean(df_all_results_15_years_more$selected_model_aic == 2))








tikz(file="R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/plot_selection_rate.tex",
     width=5,height=5, standAlone = T)






col= c("orange", "blue4")
plot(NA,
     xlim = c(1, 4), cex.lab = 1.3,
     ylim = c(.6, 1),
     las = 2, ylab = "", xaxt = "n", xlab = NA, yaxt = "n"
)
for (i in 1:15) {
  abline(v = i, col = "grey80")
}
y_ticks <- seq(from = .6, to = 1, by = .05)
for (i in y_ticks) {
  abline(h = i, col = "grey80")
}

axis(2, at = y_ticks, labels = y_ticks * 100, las = 1)
axis(1, at = 1:4, labels = c("18.36", "23.36 ", "28.36 ", "33.36"), las = 1)
mtext(side=2, text = "Empirical selection rate of correct model", line = 2.5)
points(1:4, y = correct_selection_rate_gmwmx, col = col[1])
lines(1:4, y = correct_selection_rate_gmwmx, col = col[1])
points(1:4, y = correct_selection_rate_aic, col = col[2])
lines(1:4, y = correct_selection_rate_aic, col = col[2])





dev.off()


#  compile in pdf
system("pdflatex -output-directory='R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/' R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/plot_selection_rate.tex")











# ------------------------------------------ empirical coverage and selection rate









tikz(file="R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/emp_coverage_wn_matern_rw_w_missing_w_mdl_selection_and_selection_rate.tex",
     width=8,height=4.2, standAlone = T)



pt_cex_size=1.7
m <- matrix(c(1,3,2,4),  nrow = 2, ncol = 2, byrow = TRUE)
layout(mat = m, heights = c(.1,1), widths = c(1,1.05))
col= c("orange", "blue4")
par(mar = c(0, 0, 0, 0))
plot.new()
cex_legend = 1.7
legend(x=0.2, y=1,
       horiz = T, legend = c("WAMORE", "MLE"),pch=16,
       pt.cex=pt_cex_size,
       col =col,
       lty=1,cex=cex_legend,lwd=2,
       bty = "n"
)
nominal_coverage <- .95

par(mar=c(5,6,1,1))
plot(NA,
     xlim = c(1, 4), cex.lab = 1.3,
     ylim = c(.6, 1),
     las = 2, ylab = "", xaxt = "n", xlab = NA, yaxt = "n"
)
cex_lab=1.6
mtext(side = 2, "Empirical coverage \\%",  line = 3.6, cex=cex_lab)
nsim <- 1000
limits_error_sim <- nominal_coverage + c(1, -1) * 2 * sqrt((nominal_coverage * (1 - nominal_coverage)) / nsim)
rect(-4,
     ybottom = limits_error_sim[1], xleft = 16, ytop = limits_error_sim[2],
     col = "#d8d8d8", border = NA
)
for (i in 1:15) {
  abline(v = i, col = "grey80")
}
y_ticks <- seq(from = .6, to = 1, by = .05)
for (i in y_ticks) {
  abline(h = i, col = "grey80")
}

abline(h = nominal_coverage)
box()
# abline(v = c(5.5, 10.5), col = "black")

start_date <- 52342
end_date_signal <- 59030
(end_date_signal-start_date  ) /364.25

cex_axis=1.6
axis(2, at = y_ticks, labels = y_ticks * 100, las = 1, cex.axis=cex_axis)
axis(1, at = 1:4, labels = c("18.36", "23.36 ", "28.36 ", "33.36"), las = 1, , cex.axis=cex_axis)

mtext(side=1, text = "Sample size (Years)",  line = 3.1, cex = cex_lab)

points(1:4, y = coverage_at_selected_model_gmwmx, col = col[1], pch=16,cex=pt_cex_size)
lines(1:4, y = coverage_at_selected_model_gmwmx, col = col[1], lwd=2)
points(1:4, y = coverage_at_selected_model_aic, col = col[2], pch=16,cex=pt_cex_size)
lines(1:4, y = coverage_at_selected_model_aic, col = col[2],lwd=2)




par(mar = c(0, 0, 0, 0))
plot.new()
legend(x=0.2, y=1,
       horiz = T, legend = c("WAMORE", "AIC"),pch=16,
       pt.cex=pt_cex_size,
       col =col,lwd=2,
       lty=1,cex=cex_legend,
       bty = "n"
)


par(mar=c(5,7.5,1,1))
plot(NA,
     xlim = c(1, 4), cex.lab = 1.3,
     ylim = c(.6, 1),
     las = 2, ylab = "", xaxt = "n", xlab = NA, yaxt = "n"
)
for (i in 1:15) {
  abline(v = i, col = "grey80")
}
y_ticks <- seq(from = .6, to = 1, by = .05)
for (i in y_ticks) {
  abline(h = i, col = "grey80")
}

axis(2, at = y_ticks, labels = y_ticks * 100, las = 1, cex.axis=cex_axis)
axis(1, at = 1:4, labels = c("18.36", "23.36 ", "28.36 ", "33.36"), las = 1, cex.axis=cex_axis)
mtext(side=2, text = "Empirical selection rate of \n the correct model", line = 3.6, cex = cex_lab)
points(1:4, y = correct_selection_rate_gmwmx, col = col[1], pch=16,cex=pt_cex_size )
lines(1:4, y = correct_selection_rate_gmwmx, col = col[1], lwd=2)
points(1:4, y = correct_selection_rate_aic, col = col[2], pch=16,cex=pt_cex_size )
lines(1:4, y = correct_selection_rate_aic, col = col[2], lwd=2)




mtext(side=1, text = "Sample size (Years)",  line = 3.1, cex = cex_lab)






dev.off()


#  compile in pdf
system("pdflatex -output-directory='R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/' R/test_for_emulation_study/simu_wn_matern_rw_w_missing_w_mdl_selection/plots/emp_coverage_wn_matern_rw_w_missing_w_mdl_selection_and_selection_rate.tex")



# ------------------------------------------------------




# check id where the model is correctly selected
id_correct_model_selected_gmwmx = which(df_all_results$selected_model_gmwmx == 2)
id_correct_model_selected_aic = which(df_all_results$selected_model_aic == 2)

# check id where the model is not correclty identified
id_incorrect_model_selected_gmwmx = which(df_all_results$selected_model_gmwmx == 1)
id_incorrect_model_selected_aic = which(df_all_results$selected_model_aic == 1)

# check coverage on incorrect model selected
mean(df_all_results[id_incorrect_model_selected_gmwmx, "trend_inside_ci_gmwmx"])
mean(df_all_results[id_incorrect_model_selected_aic, "trend_inside_ci_mle"])

# check coverage on these simulation
mean(df_all_results[id_correct_model_selected_gmwmx, "trend_inside_ci_gmwmx"])
mean(df_all_results[id_correct_model_selected_aic, "trend_inside_ci_mle"])

nsim <-1000
nominal_coverage = .95
limits_error_sim <- nominal_coverage + c(-1,1) * 2 * sqrt((nominal_coverage * (1 - nominal_coverage)) / nsim)
limits_error_sim

# check std
std_mle_at_true_model = df_all_results[id_correct_model_selected_aic, "std_beta_hat_trend_mle_at_selected_model_aic"]
std_gmwmx_at_true_model = df_all_results[id_correct_model_selected_gmwmx, "std_beta_hat_trend_gmwmx_at_selected_model_gmwmx"]

boxplot(std_gmwmx_at_true_model,
        std_mle_at_true_model
        )



