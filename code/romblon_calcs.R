library(ape)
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
