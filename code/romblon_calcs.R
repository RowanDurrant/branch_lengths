library(ape)
library("plotrix")
library(data.table)
library(castor)
source("code/estimate_function.R")
accuracy_df = read.csv("output/accuracy_glmmtmb.csv")

tmtree_consensus = read.csv("romblon_data/links_consensus_consistent.csv")
SI = mean(tmtree_consensus$t_diff_median_days, na.rm=T)/365  #95CI 27.32037 30.07385

clock_posterior = fread("romblon_data/run4_4_ph_wg_299.c.nc_gtrFIG4_3partn_unrel_coBayeSky.log.txt", 
                        select = "meanRate")$meanRate
clock_posterior = clock_posterior[round(length(clock_posterior)*0.1):length(clock_posterior)]
clock_rate_philippines = mean(clock_posterior)

MR_mean = clock_rate_philippines*SI
MR_BEAST = clock_posterior*SI

tree = read.tree("romblon_data/romblon_n14.nwk")

estimate_Size(tree, MR_mean, accuracy_df)
estimate_Size(tree, MR_BEAST, accuracy_df)
#N 61 (28, 136)
#p 0.228 (0.102, 0.505)

24/0.1862393 #129
24/0.1387111 #173
24/0.2463516 #97

29/105 #0.276

system.time(estimate_Size(tree, MR_mean, accuracy_df)) #0.142 seconds
system.time(estimate_Size(tree, MR_BEAST, accuracy_df)) #0.193 seconds
