library(ape)
library("plotrix")
library(data.table)
# back of the envelope Romblon calculations-----------------------------------
tmtree_consensus = read.csv("../outbreak_romblon_PHL/output/tm_trees/links_consensus_consistent.csv")
SI = mean(tmtree_consensus$t_diff_median_days, na.rm=T)/365  #95CI 27.32037 30.07385
clock_rate_philippines = 0.000222211
MR = clock_rate_philippines*SI

clusters = read.csv("../outbreak_romblon_PHL/output/phylogenetic_distances/0.0004clust.csv")

romblon.tree=read.tree("../outbreak_romblon_PHL/output/phylogenetic_distances/romblonSeq_24.nwk")
library(castor)
cluster1_sub = get_subtree_with_tips(romblon.tree,
                                 clusters$X[clusters$x == 1])
cluster3_sub = get_subtree_with_tips(romblon.tree,
                                     clusters$X[clusters$x == 3])
cluster5_sub = get_subtree_with_tips(romblon.tree,
                                     clusters$X[clusters$x == 5])


est1 = (MR/(2*mean(cluster1_sub$subtree$edge.length)))^2 #0.08118823
length(cluster1_sub$subtree$tip.label)/est1 #172.4388

est3 = (MR/(2*mean(cluster3_sub$subtree$edge.length)))^2 #0.008626091
length(cluster3_sub$subtree$tip.label)/est3 #347.7821

est5 = (MR/(2*mean(cluster5_sub$subtree$edge.length)))^2 #0.01479666
length(cluster5_sub$subtree$tip.label)/est5 #337.9142

(length(cluster1_sub$subtree$tip.label)+length(cluster3_sub$subtree$tip.label)+
  length(cluster5_sub$subtree$tip.label))/est1


##sample from distributions for clock rate, GI, CI for branch length?
##using code from mutation rates MS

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

##this log file is the one generated from all WGS by Essel- 
##looks like the ESS for clock rate is v low though which might be causing problems
clock_posterior = fread("../../../Macintosh HD/Users/rowandurrant/Downloads/3_ph_wg_299.c.nc_gtrFIG4_3partn_unreexp_coBayeSky.log.txt", 
                        select = "meanRate")$meanRate
clock_posterior = clock_posterior[round(length(clock_posterior)*0.1):length(clock_posterior)]
si <- tmtree_consensus$t_diff_median_days[is.na(tmtree_consensus$t_diff_median_days) == F]/365
SI_posterior = logPost(si, length(clock_posterior))

par(mfrow = c(1,2))
hist(SI_posterior)
hist(clock_posterior)

#bootstrapping?? from https://stats.stackexchange.com/questions/503723/confidence-interval-for-sample-that-is-not-normal-distributed
require(boot)
b <- boot(cluster1_sub$subtree$edge.length, statistic = function(x, w) mean(x[w]), 
          R = length(clock_posterior), sim = "ordinary")

hist(b$t)
mean(b$t); mean(cluster1_sub$subtree$edge.length)

combined_all = ((SI_posterior*clock_posterior)/(2*b$t))^2
hist(combined_all)
##issue here is that we can get results above 1
##which obviously isn't possible. Any way to constrain this?
hist(combined_all[combined_all <= 1]) 
mean(combined_all[combined_all <= 1])
quantile(combined_all[combined_all <= 1], c(.025, 0.975))
