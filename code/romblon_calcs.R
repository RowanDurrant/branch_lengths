library(ape)
library("plotrix")
library(data.table)
library(castor)

# back of the envelope Romblon calculations-----------------------------------
tmtree_consensus = read.csv("romblon_data/links_consensus_consistent.csv")
SI = mean(tmtree_consensus$t_diff_median_days, na.rm=T)/365  #95CI 27.32037 30.07385

clock_posterior = fread("romblon_data/run4_4_ph_wg_299.c.nc_gtrFIG4_3partn_unrel_coBayeSky.log.txt", 
                        select = "meanRate")$meanRate
clock_posterior = clock_posterior[round(length(clock_posterior)*0.1):length(clock_posterior)]
clock_rate_philippines = mean(clock_posterior)

source("code/introduced_error_calc.R")
e_values = introduced_error(14, 10000)
e = mean(e_values)

MR = clock_rate_philippines*SI

#cluster 1 only
mean_branch_lengths = read.csv("romblon_data/romblon_lengths.csv")$branch_length

est1 = (MR/(2*e*mean(mean_branch_lengths)))^2 #0.1485333
14/est1 #94.25493
24/est1 #total outbreak size 161.5799 if no bias in detection prob between clusters

##Confidence interval -----------------------------------------------------------

##Jonathan's function
logPost <- function(dat, psamps){
  d <- log(dat)
  sig <- sd(d)
  mu <- mean(d)
  n <- length(d)
  musamp <- rnorm(psamps, mu, sig/sqrt(n))
  sigsamp <- sig*rchisq(psamps, n)/n
  return(exp(musamp+sigsamp^2/2))
}

set.seed(27354)

si <- tmtree_consensus$t_diff_median_days[is.na(tmtree_consensus$t_diff_median_days) == F]/365
SI_posterior = logPost(si, length(clock_posterior))

par(mfrow = c(1,2))
hist(SI_posterior)
hist(clock_posterior)

#assumption error -----------------------------
#bootstrap
combined_all = c()
for(b in 1:10000){
  choose_SI = sample(SI_posterior, 1)
  choose_SR = sample(clock_posterior, 1)
  choose_BL = sample(mean_branch_lengths, 1)
  choose_e = sample(e_values, 1)
  combined_all = append(combined_all, 
                        ((choose_SI*choose_SR)/(2*choose_e*choose_BL))^2)
}

hist(combined_all)
mean(combined_all) #0.1762298
quantile(combined_all, c(.025, 0.975)) #0.1352079 0.2280969

14/quantile(combined_all, c(.025, 0.975)) #103.54425  61.37744, cluster 1
24/quantile(combined_all, c(.025, 0.975)) #177.5044 105.2185, whole outbreak

14/mean(combined_all) #79.44171
24/mean(combined_all) #136.1858

45/(24/mean(combined_all)) #0.3304309 detection rate
