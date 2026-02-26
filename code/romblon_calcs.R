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
#N 75 (57, 102)
#p 0.187 (0.138, 0.245)

24/0.1870749 #128
24/0.137802 #174
24/0.24532 #98

45/128 #0.352

system.time(estimate_Size(tree, MR_mean, accuracy_df)) #0.048 seconds
system.time(estimate_Size(tree, MR_BEAST, accuracy_df)) #0.295 seconds
