rm(list=ls())

# load initial size
load("R/test_for_emulation_study/simu_wn_matern_rw_w_missing/results/df_result_simu_wn_matern_rw_w_missing_2025-02-26_20-23-51.922781.rda")
df_all_results_init_size = df_all_results
mean(df_all_results_init_size$trend_inside_ci_mle)
rm(df_all_results)

# load 5 years more
load("R/test_for_emulation_study/simu_wn_matern_rw_w_missing/results/df_result_simu_wn_matern_rw_w_missing_2025-03-05_08-56-22.823985_5_years_more_than_data.rda")
df_all_results_5_year_more = df_all_results
mean(df_all_results_5_year_more$trend_inside_ci_mle)
rm(df_all_results)

# load 10 years more
load("R/test_for_emulation_study/simu_wn_matern_rw_w_missing/results/df_result_simu_wn_matern_rw_w_missing_2025-03-05_18-52-52.002178_10_years_more.rda")
df_all_results_10_year_more = df_all_results
mean(df_all_results_10_year_more$trend_inside_ci_mle)
rm(df_all_results)

# load 15 years more
load("R/test_for_emulation_study/simu_wn_matern_rw_w_missing/results/df_result_simu_wn_matern_rw_w_missing_2025-03-12_15-59-28.983877_15_years_more.rda")
df_all_results_15_year_more = df_all_results
mean(df_all_results_15_year_more$trend_inside_ci_mle)
rm(df_all_results)



# check
# on initial size
mean(df_all_results_init_size$trend_inside_ci_gmwmx)
mean(df_all_results_init_size$trend_inside_ci_mle)

mean(df_all_results_5_year_more$trend_inside_ci_gmwmx)
mean(df_all_results_5_year_more$trend_inside_ci_mle)

mean(df_all_results_10_year_more$trend_inside_ci_gmwmx)
mean(df_all_results_10_year_more$trend_inside_ci_mle)


mean(df_all_results_15_year_more$trend_inside_ci_gmwmx)
mean(df_all_results_15_year_more$trend_inside_ci_mle)







#--------------------------------------- do plot of coverage 


coverage_aic = c(mean(df_all_results_init_size$trend_inside_ci_mle),
                                   mean(df_all_results_5_year_more$trend_inside_ci_mle),
                                   mean(df_all_results_10_year_more$trend_inside_ci_mle),
                 mean(df_all_results_15_year_more$trend_inside_ci_mle))



coverage_gmwmx = c(mean(df_all_results_init_size$trend_inside_ci_gmwmx),
                                     mean(df_all_results_5_year_more$trend_inside_ci_gmwmx),
                                     mean(df_all_results_10_year_more$trend_inside_ci_gmwmx),
                   mean(df_all_results_15_year_more$trend_inside_ci_gmwmx)
)













tikz(file="R/test_for_emulation_study/simu_wn_matern_rw_w_missing/plot/plot_emp_coverage_wn_matern_rw_w_missing.tex",
     width=6,height=6, standAlone = T)




# ------------------------- start plot
m <- matrix(c(1,2),  nrow = 2, ncol = 1, byrow = TRUE)
layout(mat = m, heights = c(.1,1))
col= c("orange", "blue4")
par(mar = c(0, 0, 0, 0))
plot.new()
pt_cex_size=1.5
cex_legend = 1.8
legend(x=0.2, y=1,
       horiz = T, legend = c("WAMORE", "MLE"),
       col =col,pch=16,
       pt.cex=pt_cex_size,cex = cex_legend,
       lty=1, lwd=2,,
       bty = "n"
)
nominal_coverage <- .95

par(mar=c(6.7,6.7,1,1))
plot(NA,
     xlim = c(1, 4), cex.lab = 1.3,
     ylim = c(.6, 1),
     las = 2, ylab = "", xaxt = "n", xlab = NA, yaxt = "n"
)
cex_label = 2.5
mtext(side = 2, "Empirical coverage \\%",  line = 4.2, cex = cex_label)
mtext(side=1, text = "Sample size (Years)",  line = 4.2, cex = cex_label)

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


abline(h = nominal_coverage, lwd=2)
box()
# abline(v = c(5.5, 10.5), col = "black")

start_date <- 52342
end_date_signal <- 59030
(end_date_signal-start_date  ) /364.25

cex_axis=1.7
axis(2, at = y_ticks, labels = y_ticks * 100, las = 1, cex.axis=cex_axis)
axis(1, at = 1:4, labels = c("18.36", "23.36 ", "28.36 ", "33.36 "), las = 1, cex.axis=cex_axis)

points(1:4, y = coverage_gmwmx, col = col[1], pch=16,cex=pt_cex_size)
lines(1:4, y = coverage_gmwmx, col = col[1], lwd=2)
points(1:4, y = coverage_aic, col = col[2], pch=16,cex=pt_cex_size)
lines(1:4, y = coverage_aic, col = col[2], lwd=2)


dev.off()



#  compile in pdf
system("pdflatex -output-directory='R/test_for_emulation_study/simu_wn_matern_rw_w_missing/plot/' R/test_for_emulation_study/simu_wn_matern_rw_w_missing/plot/plot_emp_coverage_wn_matern_rw_w_missing.tex")












##------------------------ chekc media ratio

alpha=.05

quantile_normal = qnorm(1-alpha/2)

# init size
df_all_results_init_size$upper_ci_gmwmx = df_all_results_init_size$beta_hat_trend_gmwmx  + quantile_normal *   df_all_results_init_size$std_beta_hat_trend_gmwmx
df_all_results_init_size$lower_ci_gmwmx = df_all_results_init_size$beta_hat_trend_gmwmx  - quantile_normal *   df_all_results_init_size$std_beta_hat_trend_gmwmx
df_all_results_init_size$length_ci_gmwmx = df_all_results_init_size$upper_ci_gmwmx -df_all_results_init_size$lower_ci_gmwmx


df_all_results_init_size$upper_ci_mle = df_all_results_init_size$beta_hat_trend_mle  + quantile_normal *   df_all_results_init_size$std_beta_hat_trend_mle
df_all_results_init_size$lower_ci_mle = df_all_results_init_size$beta_hat_trend_mle  - quantile_normal *   df_all_results_init_size$std_beta_hat_trend_mle
df_all_results_init_size$length_ci_mle = df_all_results_init_size$upper_ci_mle -df_all_results_init_size$lower_ci_mle


# 5 years mode
df_all_results_5_year_more$upper_ci_gmwmx = df_all_results_5_year_more$beta_hat_trend_gmwmx  + quantile_normal *   df_all_results_5_year_more$std_beta_hat_trend_gmwmx
df_all_results_5_year_more$lower_ci_gmwmx = df_all_results_5_year_more$beta_hat_trend_gmwmx  - quantile_normal *   df_all_results_5_year_more$std_beta_hat_trend_gmwmx
df_all_results_5_year_more$length_ci_gmwmx = df_all_results_5_year_more$upper_ci_gmwmx -df_all_results_5_year_more$lower_ci_gmwmx


df_all_results_5_year_more$upper_ci_mle = df_all_results_5_year_more$beta_hat_trend_mle  + quantile_normal *   df_all_results_5_year_more$std_beta_hat_trend_mle
df_all_results_5_year_more$lower_ci_mle = df_all_results_5_year_more$beta_hat_trend_mle  - quantile_normal *   df_all_results_5_year_more$std_beta_hat_trend_mle
df_all_results_5_year_more$length_ci_mle = df_all_results_5_year_more$upper_ci_mle -df_all_results_5_year_more$lower_ci_mle


# 10
df_all_results_10_year_more$upper_ci_gmwmx = df_all_results_10_year_more$beta_hat_trend_gmwmx  + quantile_normal *   df_all_results_10_year_more$std_beta_hat_trend_gmwmx
df_all_results_10_year_more$lower_ci_gmwmx = df_all_results_10_year_more$beta_hat_trend_gmwmx  - quantile_normal *   df_all_results_10_year_more$std_beta_hat_trend_gmwmx
df_all_results_10_year_more$length_ci_gmwmx = df_all_results_10_year_more$upper_ci_gmwmx -df_all_results_10_year_more$lower_ci_gmwmx


df_all_results_10_year_more$upper_ci_mle = df_all_results_10_year_more$beta_hat_trend_mle  + quantile_normal *   df_all_results_10_year_more$std_beta_hat_trend_mle
df_all_results_10_year_more$lower_ci_mle = df_all_results_10_year_more$beta_hat_trend_mle  - quantile_normal *   df_all_results_10_year_more$std_beta_hat_trend_mle
df_all_results_10_year_more$length_ci_mle = df_all_results_10_year_more$upper_ci_mle -df_all_results_10_year_more$lower_ci_mle


# 15 years more
df_all_results_15_year_more$upper_ci_gmwmx = df_all_results_15_year_more$beta_hat_trend_gmwmx  + quantile_normal *   df_all_results_15_year_more$std_beta_hat_trend_gmwmx
df_all_results_15_year_more$lower_ci_gmwmx = df_all_results_15_year_more$beta_hat_trend_gmwmx  - quantile_normal *   df_all_results_15_year_more$std_beta_hat_trend_gmwmx
df_all_results_15_year_more$length_ci_gmwmx = df_all_results_15_year_more$upper_ci_gmwmx -df_all_results_15_year_more$lower_ci_gmwmx


df_all_results_15_year_more$upper_ci_mle = df_all_results_15_year_more$beta_hat_trend_mle  + quantile_normal *   df_all_results_15_year_more$std_beta_hat_trend_mle
df_all_results_15_year_more$lower_ci_mle = df_all_results_15_year_more$beta_hat_trend_mle  - quantile_normal *   df_all_results_15_year_more$std_beta_hat_trend_mle
df_all_results_15_year_more$length_ci_mle = df_all_results_15_year_more$upper_ci_mle -df_all_results_15_year_more$lower_ci_mle



median(df_all_results_init_size$length_ci_gmwmx / df_all_results_init_size$length_ci_mle)
median(df_all_results_5_year_more$length_ci_gmwmx / df_all_results_5_year_more$length_ci_mle)
median(df_all_results_10_year_more$length_ci_gmwmx / df_all_results_10_year_more$length_ci_mle)
median(df_all_results_15_year_more$length_ci_gmwmx / df_all_results_15_year_more$length_ci_mle)






# ---------------------------------------------------------------------

# parameters
boxplot(df_all_results_init_size$sigma_2_wn_hat_gmwmx,
        df_all_results_5_year_more$sigma_2_wn_hat_gmwmx,
        df_all_results_10_year_more$sigma_2_wn_hat_gmwmx,
        df_all_results_init_size$sigma_2_wn_hat_gmwmx,
        
        df_all_results_init_size$sigma_2_wn_hat_mle,
        df_all_results_5_year_more$sigma_2_wn_hat_mle,
        df_all_results_10_year_more$sigma_2_wn_hat_mle,
        df_all_results_init_size$sigma_2_wn_hat_mle,
        outline=F)
abline(h=unique(df_all_results_init_size$sigma_2_wn))






boxplot(df_all_results_init_size$sigma_2_matern_hat_gmwmx, 
        df_all_results_5_year_more$sigma_2_matern_hat_gmwmx, 
        df_all_results_10_year_more$sigma_2_matern_hat_gmwmx, 
        df_all_results_init_size$sigma_2_matern_hat_gmwmx, 
        
        
        
        df_all_results_init_size$sigma_2_matern_hat_mle,
     
        df_all_results_5_year_more$sigma_2_matern_hat_mle,
        df_all_results_10_year_more$sigma_2_matern_hat_mle,
        df_all_results_init_size$sigma_2_matern_hat_mle,
        
        
        outline=F)
abline(h=unique(df_all_results_init_size$sigma_2_matern))



# -------------- lambda

boxplot(df_all_results_init_size$lambda_hat_gmwmx, 
        df_all_results_5_year_more$lambda_hat_gmwmx, 
        df_all_results_10_year_more$lambda_hat_gmwmx, 
        df_all_results_init_size$lambda_hat_gmwmx, 
        
        
        
        df_all_results_init_size$lambda_hat_mle,
        
        df_all_results_5_year_more$lambda_hat_mle,
        df_all_results_10_year_more$lambda_hat_mle,
        df_all_results_init_size$lambda_hat_mle,
        
        
        outline=F)


abline(h=unique(df_all_results_init_size$lambda))


# ------------------------------ alpha


boxplot(df_all_results_init_size$alpha_hat_gmwmx, 
        df_all_results_5_year_more$alpha_hat_gmwmx, 
        df_all_results_10_year_more$alpha_hat_gmwmx, 
        df_all_results_init_size$alpha_hat_gmwmx, 
        
        
        
        df_all_results_init_size$alpha_hat_mle,
        
        df_all_results_5_year_more$alpha_hat_mle,
        df_all_results_10_year_more$alpha_hat_mle,
        df_all_results_init_size$alpha_hat_mle,
        
        
        outline=F)


abline(h=unique(df_all_results_init_size$alpha))






# ------------------------------------------- sigma2 rw



boxplot(df_all_results_init_size$sigma_2_rw_hat_gmwmx, 
        df_all_results_5_year_more$sigma_2_rw_hat_gmwmx, 
        df_all_results_10_year_more$sigma_2_rw_hat_gmwmx, 
        df_all_results_init_size$sigma_2_rw_hat_gmwmx, 
        
        
        
        df_all_results_init_size$sigma_2_rw_hat_mle,
        
        df_all_results_5_year_more$sigma_2_rw_hat_mle,
        df_all_results_10_year_more$sigma_2_rw_hat_mle,
        df_all_results_init_size$sigma_2_rw_hat_mle,
        
        
        outline=F)




abline(h=unique(df_all_results_init_size$sigma_2_rw))





boxplot(df_all_results_init_size$std_beta_hat_trend_gmwmx, df_all_results_init_size$std_beta_hat_trend_mle)
boxplot(df_all_results_init_size$time_gmwmx, df_all_results_init_size$time_mle)
