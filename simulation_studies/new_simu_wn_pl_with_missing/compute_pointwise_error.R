rm(list=ls())

B = 500
nsetting = 1
nsimu=10000
alpha=.05
mymat = matrix(NA, ncol=nsimu, nrow = 2)
for( i in seq(nsimu)){
  y = rbinom(n = nsetting, size = B, prob = alpha) / B
  mymat[,i] = range(y)
}
beta = .05
quantile(mymat[1,], probs = c(beta/2))
quantile(mymat[2,], probs = c(1-beta/2))
# 95 % 