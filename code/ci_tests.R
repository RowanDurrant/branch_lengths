library(ape)
library("plotrix")
library(data.table)
library(castor)
# back of the envelope Romblon calculations-----------------------------------
tmtree_consensus = read.csv("output/ci_testing/simSubsampled_1.7_1_0.002_70_0.01.csv")
SI = mean(tmtree_consensus$transD - tmtree_consensus$infD, na.rm=T)  #95CI 27.32037 30.07385

clock_posterior = fread("output/ci_testing/simSubsampled_1.7_1_0.002_70_0.01.log", 
                        select = "meanRate")$meanRate
clock_posterior = clock_posterior[round(length(clock_posterior)*0.1):length(clock_posterior)]
clock_rate_philippines = mean(clock_posterior)
MR = clock_rate_philippines*SI

#cluster 1 only
tree = read.tree("output/ci_testing/simSubsampled_1.7_1_0.002_70_0.01.fasta.treefile")
mean_branch_lengths = mean(tree$edge.length)

(MR/(2*mean(mean_branch_lengths)))^2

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

si <- (tmtree_consensus$transD - tmtree_consensus$infD)
SI_posterior = logPost(si, length(clock_posterior))

par(mfrow = c(1,2))
hist(SI_posterior)
hist(clock_posterior)

#bootstrap
combined_all = c()
for(b in 1:10000){
  choose_SI = sample(SI_posterior, 1)
  choose_SR = sample(clock_posterior, 1)
  choose_BL = sample(mean_branch_lengths, 1)
  
  combined_all = append(combined_all, 
                        ((choose_SI*choose_SR)/(2*choose_BL))^2)
}

hist(combined_all[combined_all <=1])
mean(combined_all[combined_all <=1])
quantile(combined_all[combined_all <=1], c(.025, 0.975))
