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

MR = clock_rate_philippines*SI

#cluster 1 only
mean_branch_lengths = read.csv("romblon_data/romblon_lengths.csv")$branch_length
mean_branchlength = mean(mean_branch_lengths)
tips = 14

f = function(p, m = MR, 
             S = tips, L = mean_branchlength){
  2*L*sqrt(p) - (m*(S-p)/(S-1))
  
}

est1 = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA) #0.1681504
14/est1 #83.25882
24/est1 #total outbreak size 142.7294 if no bias in detection prob between clusters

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

#bootstrap
combined_all = c()
for(b in 1:10000){
  MR = sample(SI_posterior, 1)*sample(clock_posterior, 1)
  mean_branchlength = sample(mean_branch_lengths, 1)
  combined_all = append(combined_all, 
            tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA))
}

hist(combined_all)
mean(combined_all) #0.1723442
quantile(combined_all, c(.025, 0.975)) #0.1323520 0.2210407

14/quantile(combined_all, c(.025, 0.975)) #105.77855  63.33676, cluster 1
24/quantile(combined_all, c(.025, 0.975)) #181.3347 108.5773 , whole outbreak

14/mean(combined_all) #81.23277
24/mean(combined_all) #139.2562

45/(24/mean(combined_all)) #0.3231454 detection rate


##wider cluster 1-----------------------------------------------------
tmtree_consensus = read.csv("romblon_data/links_consensus_consistent.csv")
SI = mean(tmtree_consensus$t_diff_median_days, na.rm=T)/365  #95CI 27.32037 30.07385

clock_posterior = fread("romblon_data/run4_4_ph_wg_299.c.nc_gtrFIG4_3partn_unrel_coBayeSky.log.txt", 
                        select = "meanRate")$meanRate
clock_posterior = clock_posterior[round(length(clock_posterior)*0.1):length(clock_posterior)]
clock_rate_philippines = mean(clock_posterior)

MR = clock_rate_philippines*SI

#cluster 1 only
tree = read.tree("romblon_data/lineages123_20seqs.treefile")
mean_branchlength = mean(tree$edge.length)
tips = length(tree$tip.label)

f = function(p, m = MR, 
             S = tips, L = mean_branchlength){
  2*L*sqrt(p) - (m*(S-p)/(S-1))
  
}

est1 = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA) #0.04114969
tips/est1 #486
24/est1 #total outbreak size 583 if no bias in detection prob between clusters