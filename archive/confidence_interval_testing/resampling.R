library(ggplot2)
library(ggpubr)
library(ape)
library(seqinr)
library(scales)
set.seed(8593693)

point_estimates = c()
true_values = c()
upper = c()
lower = c()
prop_seqd = c()
ids = c()

for(k in c(0.01, 0.02, 0.05, 0.1, 0.15, 0.2,
           0.3, 0.4, 0.5)){
  outbreak_size = c()
  in_95ci = c()
  
  for(j in 1:273){
    if(file.exists(paste0("output/simulation_trees/simSubsampled_1.7_1_0.002_",j,"_",k,".fasta.treefile"))){
      df = read.csv(paste0("output/simulation_output/simFullCases_perTime_1.7_1_0.002_",j,".csv"))
      seqs = read.fasta(paste0("output/simulation_subsampled/old/simSubsampled_1.7_1_0.002_",j,"_",k,".fasta"))
      mytree = read.tree(paste0("output/simulation_trees/simSubsampled_1.7_1_0.002_",j,"_",k,".fasta.treefile"))
      tips = length(mytree$tip.label)
      prop_seqd = append(prop_seqd, k); print(k)
      ids = append(ids, j)
      mean_branchlength = mean(mytree$edge.length)
      MR = 0.002 * mean(df$transD - df$infD)/365
      
      f = function(p, m = MR, 
                   S = tips, L = mean_branchlength){
        2*L*sqrt(p) - (m*(S-p)/(S-1))
        
      }
      
      estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
      point_estimate = tips/estimate_meanbranch_uniroot
      point_estimates = append(point_estimates, point_estimate)
      true_value = nrow(df)
      sample_size = c()
      estimate = c()
      for(i in 1:100){
        to_keep = sample(mytree$tip.label,sample(5:length(mytree$tip.label), 1))
        tree = keep.tip(mytree, to_keep)
        tips = length(to_keep)
        mean_branchlength = mean(tree$edge.length)
        sample_size = append(sample_size, tips)
        prop = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
        estimate = append(estimate, tips/prop)
      }
      
      quants = quantile(estimate, c(0.025, 0.975), na.rm = T)
      true_values = append(true_values, true_value)
      upper = append(upper, quants[2])
      lower = append(lower, quants[1])
    }
  }
}

df2 = as.data.frame(cbind(ids, prop_seqd, true_values, point_estimates, upper, lower))
df2$within_bounds = true_values > lower & true_values < upper

ggplot(data = df2, aes(x = point_estimates/true_values, y = as.factor(ids)))+
  geom_point(aes(colour = within_bounds))+
  geom_vline(xintercept = 1)+
  geom_errorbar(aes(xmin=lower/true_values, xmax=upper/true_values, colour = within_bounds), width=.1) +
  facet_wrap(~prop_seqd)+
  theme_bw()
