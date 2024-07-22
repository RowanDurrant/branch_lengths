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

clusters = read.csv("romblon_data/0.0004clust.csv")

#incorporate multiple tree building repeats
#cluster 1 has 14 sequences
mean_branch_lengths = c()
for(i in 1:10){
  romblon.tree=read.tree(paste0("output/romblon/romblonSeq_24.aln.fasta_",i,".treefile"))
  cluster1_sub = get_subtree_with_tips(romblon.tree,
                                       clusters$X[clusters$x == 1])
  mean_branch_lengths = append(mean_branch_lengths, mean(cluster1_sub$subtree$edge.length))
}

# cluster3_sub = get_subtree_with_tips(romblon.tree,
#                                      clusters$X[clusters$x == 3])
# cluster5_sub = get_subtree_with_tips(romblon.tree,
#                                      clusters$X[clusters$x == 5])
# too few sequences!!

est1 = (MR/(2*mean(mean_branch_lengths)))^2 #0.146983
14/est1 #95.24913

# est3 = (MR/(2*mean(cluster3_sub$subtree$edge.length)))^2 #0.0165
# length(cluster3_sub$subtree$tip.label)/est3 #182.2
# 
# est5 = (MR/(2*mean(cluster5_sub$subtree$edge.length)))^2 #0.0282
# length(cluster5_sub$subtree$tip.label)/est5 #177.04

24/est1 #total outbreak size 163.2842 if no bias in detection prob between clusters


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

si <- tmtree_consensus$t_diff_median_days[is.na(tmtree_consensus$t_diff_median_days) == F]/365
SI_posterior = logPost(si, length(clock_posterior))

par(mfrow = c(1,2))
hist(SI_posterior)
hist(clock_posterior)

#TO DO: add in uncertainty from tree construction

combined_all = ((SI_posterior*clock_posterior)/(2*mean_branch_lengths))^2
hist(combined_all)
##issue here is that we can get results above 1
##which obviously isn't possible. Any way to constrain this?
hist(combined_all[combined_all <= 1]) 

mean(combined_all[combined_all <= 1]) #0.1505328
quantile(combined_all[combined_all <= 1], c(.025, 0.975)) #0.1154596 0.1929618

14/0.1154596; 14/0.1929618 #72.55322 121.2545, cluster 1
24/0.1154596; 24/0.1929618 #124.3769 207.8649, whole outbreak
